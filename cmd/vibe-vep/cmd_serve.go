package main

import (
	"context"
	"fmt"
	"net"
	"net/http"
	"os"
	"os/signal"
	"path/filepath"
	"strings"
	"syscall"
	"time"

	"go.uber.org/zap"

	"github.com/inodb/vibe-vep/internal/annotate"
	"github.com/inodb/vibe-vep/internal/cache"
	"github.com/inodb/vibe-vep/internal/datasource/ensemblgenes"
	"github.com/inodb/vibe-vep/internal/datasource/ensemblmirna"
	"github.com/inodb/vibe-vep/internal/datasource/ensembltranscript"
	"github.com/inodb/vibe-vep/internal/datasource/genomeref"
	"github.com/inodb/vibe-vep/internal/datasource/hotspots"
	"github.com/inodb/vibe-vep/internal/datasource/mutationassessor"
	"github.com/inodb/vibe-vep/internal/datasource/oncokb"
	"github.com/inodb/vibe-vep/internal/datasource/pfam"
	"github.com/inodb/vibe-vep/internal/datasource/ptm"
	"github.com/inodb/vibe-vep/internal/datasource/revue"
	"github.com/inodb/vibe-vep/internal/datasource/signalmutation"
	"github.com/inodb/vibe-vep/internal/datasource/uniprot"
	"github.com/inodb/vibe-vep/internal/server"
	"github.com/spf13/cobra"
	"github.com/spf13/viper"
)

func newServeCmd(verbose *bool) *cobra.Command {
	var (
		assembly     string
		port         int
		host         string
		readTimeout  time.Duration
		writeTimeout time.Duration
	)

	cmd := &cobra.Command{
		Use:   "serve",
		Short: "Start HTTP annotation server",
		Long: `Start an HTTP server that provides variant annotation endpoints.

Loads transcript cache and annotation sources at startup, then serves
annotation requests over HTTP. Supports both Ensembl VEP REST API and
genome-nexus API compatible endpoints.

Endpoints:
  Ensembl VEP compatibility:
    GET  /ensembl/{assembly}/vep/human/region/{region}/{allele}
    POST /ensembl/{assembly}/vep/human/region
    GET  /ensembl/{assembly}/vep/human/hgvs/{notation}
    POST /ensembl/{assembly}/vep/human/hgvs

  Genome-nexus compatibility:
    GET  /genome-nexus/{assembly}/annotation/genomic/{genomicLocation}
    POST /genome-nexus/{assembly}/annotation/genomic
    GET  /genome-nexus/{assembly}/annotation/{variant}
    POST /genome-nexus/{assembly}/annotation

    Supported ?fields= enrichments (comma-separated):
      annotation_summary  Canonical transcript summary with variantClassification,
                          hgvspShort, variantType, aminoAcidRef/Alt
      clinvar             ClinVar clinical significance
      hotspots            Cancer mutation hotspots

    Always included when available:
      colocatedVariants   dbSNP RS identifiers
      hgnc_id             HGNC gene identifier (per transcript)
      protein_id          Ensembl protein ID (per transcript)
      refseq_transcript_ids  RefSeq mRNA accessions (per transcript)
      sift/polyphen       SIFT and PolyPhen-2 scores (per transcript)

    Not yet implemented (genome-nexus fields):
      mutation_assessor, my_variant_info, oncokb, ptms, nucleotide_context
      entrezGeneId (per transcript)

  Health/info:
    GET  /health
    GET  /info`,
		Example: `  # Start server (single assembly)
  vibe-vep serve --assembly GRCh38 --port 8080

  # Start server (both assemblies)
  vibe-vep serve --assembly GRCh38,GRCh37 --port 8080

  # Test endpoints
  curl "http://localhost:8080/ensembl/grch38/vep/human/region/7:140753336-140753336:1/T"
  curl "http://localhost:8080/genome-nexus/grch38/annotation/genomic/7,140753336,140753336,A,T"`,
		Args: cobra.NoArgs,
		PreRunE: func(cmd *cobra.Command, args []string) error {
			return viper.BindPFlags(cmd.Flags())
		},
		RunE: func(cmd *cobra.Command, args []string) error {
			logger, err := newLogger(*verbose)
			if err != nil {
				return fmt.Errorf("creating logger: %w", err)
			}
			defer logger.Sync()
			return runServe(logger, runServeConfig{
				assemblies:   viper.GetString("assembly"),
				host:         viper.GetString("host"),
				port:         viper.GetInt("port"),
				readTimeout:  viper.GetDuration("read-timeout"),
				writeTimeout: viper.GetDuration("write-timeout"),
				noCache:      viper.GetBool("no-cache"),
				clearCache:   viper.GetBool("clear-cache"),
			})
		},
	}

	cmd.Flags().StringVar(&assembly, "assembly", "GRCh38", "Comma-separated assemblies to load (e.g. GRCh38,GRCh37)")
	cmd.Flags().IntVar(&port, "port", 8080, "Port to listen on")
	// Loopback by default. The server has no authentication in front of
	// it, and every annotation source it holds is readable by anyone who
	// can reach the port, so a default of 0.0.0.0 publishes the whole
	// thing to the internet on any box with a public interface -- at the
	// moment someone runs it to try it out, which is the worst time to
	// find out. Pass --host 0.0.0.0 to serve a network. The container
	// images do exactly that: inside a namespace the published port is
	// the operator's choice, not the binary's.
	cmd.Flags().StringVar(&host, "host", "127.0.0.1", "Host to bind to (0.0.0.0 to serve a network)")
	cmd.Flags().DurationVar(&readTimeout, "read-timeout", 30*time.Second, "HTTP read timeout")
	cmd.Flags().DurationVar(&writeTimeout, "write-timeout", 60*time.Second, "HTTP write timeout")
	addCacheFlags(cmd)
	addAnnotateFlags(cmd)

	return cmd
}

type runServeConfig struct {
	assemblies   string
	host         string
	port         int
	readTimeout  time.Duration
	writeTimeout time.Duration
	noCache      bool
	clearCache   bool
}

func runServe(logger *zap.Logger, cfg runServeConfig) error {
	srv := server.New(logger, version)

	// Load each assembly.
	assemblyNames := strings.Split(cfg.assemblies, ",")
	var cacheResults []*cacheResult

	for _, name := range assemblyNames {
		name = strings.TrimSpace(name)
		if name == "" {
			continue
		}

		normalized, err := normalizeAssembly(name)
		if err != nil {
			return err
		}

		logger.Info("loading assembly", zap.String("assembly", normalized))
		start := time.Now()

		cr, err := loadCache(logger, normalized, cfg.noCache, cfg.clearCache)
		if err != nil {
			return fmt.Errorf("loading assembly %s: %w", normalized, err)
		}
		cacheResults = append(cacheResults, cr)

		ann := annotate.NewAnnotator(cr.cache)
		ann.SetDistance(configuredDistance())
		ann.SetLogger(logger)

		srv.AddAssembly(normalized, cr.cache, ann, cr.sources)

		// Load PFAM domain data if available.
		if pfamStore := loadPfamStore(logger, normalized); pfamStore != nil {
			srv.SetPfamStore(normalized, pfamStore)
		}

		// Load PTM data if available.
		if ptmStore := loadPtmStore(logger, normalized); ptmStore != nil {
			srv.SetPtmStore(normalized, ptmStore)
		}

		// Load the cancer hotspots table if available.
		if hotspotsStore := loadHotspotsStore(logger, normalized); hotspotsStore != nil {
			srv.SetHotspotsStore(normalized, hotspotsStore)
		}

		// Load the Ensembl transcript records if the index was built.
		if txStore := loadEnsemblTranscriptStore(logger, normalized); txStore != nil {
			srv.SetEnsemblTranscriptStore(normalized, txStore)
		}
		if sigStore := loadSignalMutationStore(logger, normalized); sigStore != nil {
			srv.SetSignalMutationStore(normalized, sigStore)
		}

		// Load Mutation Assessor predictions if the index was built.
		if maStore := loadMutationAssessorStore(logger, normalized); maStore != nil {
			srv.SetMutationAssessorStore(normalized, maStore)
		}

		// Load the reference genome, building it if prepare has not. Without
		// it hgvsg names a change where the query put it rather than where
		// HGVS requires, and the HGVS shifts stop at the edge of what the
		// transcript cache holds.
		if genome := loadGenomeReference(logger, normalized); genome != nil {
			srv.SetGenomeReference(normalized, genome)
			ann.SetReference(genome)
		}

		// Load where the mature products of each microRNA sit. Without them
		// every exonic base of a microRNA is reported as mature.
		if store := loadEnsemblMiRNA(logger, normalized); store != nil {
			ann.SetMatureMiRNA(store)
			srv.SetMatureMiRNA(store)
		}

		// Load UniProt mapping if available.
		if uniprotStore := loadUniprotStore(logger, normalized); uniprotStore != nil {
			srv.SetUniprotStore(normalized, uniprotStore)
		}

		logger.Info("assembly loaded",
			zap.String("assembly", normalized),
			zap.Int("transcripts", cr.cache.TranscriptCount()),
			zap.Int("sources", len(cr.sources)),
			zap.Duration("elapsed", time.Since(start)))
	}

	if cancer, curated := loadCancerGenes(logger, assemblyNames); len(cancer) > 0 {
		srv.SetCancerGenes(cancer, curated)
	}
	loadOverrideTranscripts(logger, srv, assemblyNames)
	if store := loadEnsemblGenes(logger, assemblyNames); store != nil {
		srv.SetEnsemblGenes(store)
	}
	if store := loadRevue(logger, assemblyNames); store != nil {
		srv.SetRevue(store)
	}

	// Ensure cleanup on shutdown.
	defer func() {
		for _, cr := range cacheResults {
			if cr.store != nil {
				cr.store.Close()
			}
			cr.closeSources()
		}
	}()

	addr := net.JoinHostPort(cfg.host, fmt.Sprintf("%d", cfg.port))

	httpServer := &http.Server{
		Addr:         addr,
		Handler:      srv.Handler(),
		ReadTimeout:  cfg.readTimeout,
		WriteTimeout: cfg.writeTimeout,
	}

	// Graceful shutdown on SIGINT/SIGTERM.
	errCh := make(chan error, 1)
	go func() {
		logger.Info("server starting", zap.String("addr", addr))
		errCh <- httpServer.ListenAndServe()
	}()

	sigCh := make(chan os.Signal, 1)
	signal.Notify(sigCh, syscall.SIGINT, syscall.SIGTERM)

	select {
	case err := <-errCh:
		if err != http.ErrServerClosed {
			return fmt.Errorf("server error: %w", err)
		}
	case sig := <-sigCh:
		logger.Info("shutting down", zap.String("signal", sig.String()))
		ctx, cancel := context.WithTimeout(context.Background(), 10*time.Second)
		defer cancel()
		if err := httpServer.Shutdown(ctx); err != nil {
			return fmt.Errorf("shutdown error: %w", err)
		}
	}

	return nil
}

// loadPfamStore loads PFAM domain data from the raw download directory.
func loadPfamStore(logger *zap.Logger, assembly string) *pfam.Store {
	rawDir := RawDir(assembly)
	if rawDir == "" {
		return nil
	}

	pfamAPath := filepath.Join(rawDir, PfamAFileName)
	biomartPath := filepath.Join(rawDir, PfamBiomartFileName)

	// Check if both files exist.
	if _, err := os.Stat(pfamAPath); err != nil {
		logger.Debug("PFAM pfamA.txt not found, skipping", zap.String("path", pfamAPath))
		return nil
	}
	if _, err := os.Stat(biomartPath); err != nil {
		logger.Debug("PFAM ensembl_biomart_pfam.txt not found, skipping", zap.String("path", biomartPath))
		return nil
	}

	start := time.Now()
	store, err := pfam.Load(pfamAPath, biomartPath)
	if err != nil {
		logger.Warn("could not load PFAM data", zap.Error(err))
		return nil
	}

	logger.Info("loaded PFAM domain data",
		zap.Int("domains", store.DomainCount()),
		zap.Int("transcripts", store.TranscriptCount()),
		zap.Duration("elapsed", time.Since(start)))

	return store
}

// loadPtmStore loads PTM data from the raw download directory.
func loadPtmStore(logger *zap.Logger, assembly string) *ptm.Store {
	rawDir := RawDir(assembly)
	if rawDir == "" {
		return nil
	}

	ptmPath := filepath.Join(rawDir, PtmFileName)
	if _, err := os.Stat(ptmPath); err != nil {
		logger.Debug("PTM data not found, skipping", zap.String("path", ptmPath))
		return nil
	}

	start := time.Now()
	store, err := ptm.Load(ptmPath)
	if err != nil {
		logger.Warn("could not load PTM data", zap.Error(err))
		return nil
	}

	logger.Info("loaded PTM data",
		zap.Int("transcripts", store.TranscriptCount()),
		zap.Duration("elapsed", time.Since(start)))

	return store
}

// loadUniprotStore loads UniProt transcript mapping from the raw download directory.
func loadUniprotStore(logger *zap.Logger, assembly string) *uniprot.Store {
	rawDir := RawDir(assembly)
	if rawDir == "" {
		return nil
	}

	uniprotPath := filepath.Join(rawDir, UniprotMappingFileName)
	if _, err := os.Stat(uniprotPath); err != nil {
		logger.Debug("UniProt mapping not found, skipping", zap.String("path", uniprotPath))
		return nil
	}

	start := time.Now()
	store, err := uniprot.Load(uniprotPath)
	if err != nil {
		logger.Warn("could not load UniProt mapping", zap.Error(err))
		return nil
	}

	logger.Info("loaded UniProt transcript mapping",
		zap.Int("mappings", store.Count()),
		zap.Duration("elapsed", time.Since(start)))

	return store
}

// loadCancerGenes loads the OncoKB cancer gene list, which decides which of
// two overlapping genes a variant is reported against. It is looked for where
// the config points, then beside the downloaded reference data, then in the
// working directory, so a checkout can serve without extra configuration.
func loadCancerGenes(logger *zap.Logger, assemblies []string) (cancer, curated map[string]bool) {
	var candidates []string
	if p := viper.GetString("oncokb.cancer-gene-list"); p != "" {
		candidates = append(candidates, p)
	}
	for _, name := range assemblies {
		normalized, err := normalizeAssembly(strings.TrimSpace(name))
		if err != nil {
			continue
		}
		if rawDir := RawDir(normalized); rawDir != "" {
			candidates = append(candidates, filepath.Join(rawDir, CancerGeneListFileName))
		}
	}
	// The cancer gene list says nothing about an assembly, so it may also sit
	// beside the per-assembly directories rather than inside one.
	if dataDir := DataDir(); dataDir != "" {
		candidates = append(candidates, filepath.Join(dataDir, CancerGeneListFileName))
	}
	candidates = append(candidates, CancerGeneListFileName)

	for _, path := range candidates {
		cgl, err := oncokb.LoadCancerGeneList(path)
		if err != nil {
			continue
		}
		cancer, curated = cgl.Genes(), cgl.CuratedGenes()
		logger.Info("loaded cancer gene list",
			zap.String("path", path),
			zap.Int("genes", len(cancer)),
			zap.Int("curated", len(curated)))
		return cancer, curated
	}

	logger.Warn("no cancer gene list found; a variant in two genes that each " +
		"name a canonical transcript may be reported against the wrong one")
	return nil, nil
}

// loadOverrideTranscripts loads every isoform override table the biomart file
// carries -- MSKCC, UniProt, Ensembl and Genome Nexus -- so a request naming
// one of them gets that table rather than a silent fallback to another.
//
// Each is read as a set of transcript ids across all genes rather than per
// gene on purpose: a gene the GENCODE release still calls by an older symbol
// -- WHSC1 where the table says NSD2 -- would otherwise lose its override
// entirely.
func loadOverrideTranscripts(logger *zap.Logger, srv *server.Server, assemblies []string) {
	for _, name := range assemblies {
		normalized, err := normalizeAssembly(strings.TrimSpace(name))
		if err != nil {
			continue
		}
		_, _, canonicalPath, _, found := FindGENCODEFiles(normalized)
		if !found || canonicalPath == "" {
			continue
		}
		bySource, err := cache.LoadCanonicalOverridesBySource(canonicalPath)
		if err != nil {
			logger.Warn("could not load isoform overrides", zap.Error(err))
			continue
		}
		counts := make([]zap.Field, 0, len(bySource)+1)
		counts = append(counts, zap.String("path", canonicalPath))
		for source, overrides := range bySource {
			extra := []string(nil)
			if source == cache.IsoformSourceMSKCC {
				extra = append(extra, cdkn2aMSKCCSecondCanonical)
			}
			srv.SetOverrideTranscripts(source, transcriptSet(overrides, extra...))
			counts = append(counts, zap.Int(source, len(overrides)))
		}
		logger.Info("loaded isoform overrides", counts...)

		if meta, err := cache.LoadGeneMetadata(canonicalPath); err != nil {
			logger.Warn("could not load gene metadata", zap.Error(err))
		} else {
			srv.SetGeneMetadata(meta)
			logger.Info("loaded gene metadata", zap.Int("genes", len(meta)))
		}

		if symbols, err := cache.LoadPreviousGeneSymbols(canonicalPath); err != nil {
			logger.Warn("could not load previous gene symbols", zap.Error(err))
		} else {
			srv.SetOfficialGeneSymbols(symbols)
			logger.Info("loaded previous gene symbols", zap.Int("symbols", len(symbols)))
		}

		return
	}
}

// cdkn2aMSKCCSecondCanonical is the one transcript genome-nexus adds to the
// MSKCC override set by hand. CDKN2A is transcribed into two proteins from
// overlapping reading frames, and MSK reports both: the table names p14ARF's
// ENST00000579755 and this is p16INK4a's.
const cdkn2aMSKCCSecondCanonical = "ENST00000304494"

// transcriptSet collects the transcript ids an override table names, plus any
// extras, dropping the version suffix so they compare against VEP's bare ids.
func transcriptSet(overrides cache.CanonicalOverrides, extra ...string) map[string]bool {
	set := make(map[string]bool, len(overrides)+len(extra))
	for _, txID := range overrides {
		if txID != "" {
			set[txID] = true
		}
	}
	for _, txID := range extra {
		set[txID] = true
	}
	return set
}

// loadEnsemblGenes loads the gene table of the release the annotation set was
// built from. VEP reports gene_symbol and hgnc_id from there rather than from
// HGNC, so without it the two drift apart as HGNC renames genes.
func loadEnsemblGenes(logger *zap.Logger, assemblies []string) *ensemblgenes.Store {
	for _, name := range assemblies {
		normalized, err := normalizeAssembly(strings.TrimSpace(name))
		if err != nil {
			continue
		}
		rawDir := RawDir(normalized)
		if rawDir == "" {
			continue
		}
		path := filepath.Join(rawDir, EnsemblGeneXrefFileName)
		store, err := ensemblgenes.Load(path)
		if err != nil {
			continue
		}
		logger.Info("loaded Ensembl gene table",
			zap.String("path", path),
			zap.Int("genes", store.Len()))
		return store
	}
	logger.Debug("no Ensembl gene table found; gene symbols come from the HGNC table")
	return nil
}

// loadEnsemblMiRNA loads where the mature products of each microRNA sit along
// their precursor. VEP reports mature_miRNA_variant only for a variant that
// touches one of them, so without the table the whole hairpin looks mature.
func loadEnsemblMiRNA(logger *zap.Logger, assembly string) *ensemblmirna.Store {
	rawDir := RawDir(assembly)
	if rawDir == "" {
		return nil
	}
	path := filepath.Join(rawDir, EnsemblMiRNAFileName)
	store, err := ensemblmirna.Load(path)
	if err != nil {
		logger.Debug("no mature miRNA table found; every microRNA exon reads as mature",
			zap.String("path", path))
		return nil
	}
	logger.Info("loaded mature miRNA coordinates",
		zap.String("path", path),
		zap.Int("transcripts", store.Len()))
	return store
}

// loadRevue loads the reVUE catalogue of published protein effects, which
// replaces a prediction wherever experiment contradicts it.
func loadRevue(logger *zap.Logger, assemblies []string) *revue.Store {
	var candidates []string
	if p := viper.GetString("revue.path"); p != "" {
		candidates = append(candidates, p)
	}
	for _, name := range assemblies {
		normalized, err := normalizeAssembly(strings.TrimSpace(name))
		if err != nil {
			continue
		}
		if rawDir := RawDir(normalized); rawDir != "" {
			candidates = append(candidates, filepath.Join(rawDir, RevueFileName))
		}
	}
	candidates = append(candidates, RevueFileName)

	for _, path := range candidates {
		store, err := revue.Load(path)
		if err != nil {
			continue
		}
		logger.Info("loaded reVUE catalogue",
			zap.String("path", path),
			zap.Int("effects", store.Count()))
		return store
	}

	logger.Debug("no reVUE catalogue found; predicted protein effects stand")
	return nil
}

// loadHotspotsStore loads the cancer hotspots table, which the
// /cancer_hotspots endpoints answer from. The configured path wins; otherwise
// it is looked for beside the other downloaded reference data.
func loadHotspotsStore(logger *zap.Logger, assembly string) *hotspots.Store {
	path := viper.GetString("annotations.hotspots")
	if path == "" {
		rawDir := RawDir(assembly)
		if rawDir == "" {
			return nil
		}
		path = filepath.Join(rawDir, HotspotsFileName)
	}
	if _, err := os.Stat(path); err != nil {
		logger.Debug("cancer hotspots not found, skipping", zap.String("path", path))
		return nil
	}

	store, err := hotspots.Load(path)
	if err != nil {
		logger.Warn("could not load cancer hotspots", zap.Error(err))
		return nil
	}
	logger.Info("loaded cancer hotspots",
		zap.String("path", path),
		zap.Int("transcripts", store.TranscriptCount()),
		zap.Int("hotspots", store.HotspotCount()))
	return store
}

// loadEnsemblTranscriptStore opens the Ensembl transcript index, if one was
// built. The /ensembl endpoints degrade to the GENCODE cache without it, so a
// missing index is not an error.
func loadEnsemblTranscriptStore(logger *zap.Logger, assembly string) *ensembltranscript.Store {
	rawDir := RawDir(assembly)
	if rawDir == "" {
		return nil
	}
	path := filepath.Join(filepath.Dir(rawDir), EnsemblTranscriptDBName)
	store, err := ensembltranscript.Open(path)
	if err != nil {
		logger.Debug("ensembl transcript index not available, serving /ensembl from the GENCODE cache",
			zap.String("path", path), zap.Error(err))
		return nil
	}
	logger.Info("loaded ensembl transcript records",
		zap.String("path", path), zap.Int("transcripts", store.Count()))
	return store
}

// loadSignalMutationStore opens the SIGNAL mutation catalogue, if one was
// built. The source is optional -- it is in genome-nexus too -- so a missing
// index is not an error; the /signal endpoints then answer empty.
func loadSignalMutationStore(logger *zap.Logger, assembly string) *signalmutation.Store {
	rawDir := RawDir(assembly)
	if rawDir == "" {
		return nil
	}
	path := filepath.Join(filepath.Dir(rawDir), SignalMutationDBName)
	store, err := signalmutation.Open(path)
	if err != nil {
		logger.Debug("signal mutation catalogue not available, /signal answers empty",
			zap.String("path", path), zap.Error(err))
		return nil
	}
	logger.Info("loaded signal mutations",
		zap.String("path", path), zap.Int("mutations", store.Count()))
	return store
}

// loadMutationAssessorStore opens the Mutation Assessor index, if one was
// built. The source is optional, so a missing index is not an error.
func loadMutationAssessorStore(logger *zap.Logger, assembly string) *mutationassessor.Store {
	cacheDir := DefaultGENCODEPath(assembly)
	if cacheDir == "" {
		return nil
	}
	dbPath := filepath.Join(cacheDir, MutationAssessorDBName)
	if !mutationassessor.Ready(dbPath) {
		logger.Debug("Mutation Assessor index not built, skipping", zap.String("path", dbPath))
		return nil
	}

	store, err := mutationassessor.Open(dbPath)
	if err != nil {
		logger.Warn("could not open Mutation Assessor index", zap.Error(err))
		return nil
	}
	logger.Info("loaded Mutation Assessor predictions", zap.String("path", dbPath))
	return store
}

// loadGenomeReference opens the reference index hgvsg is renormalised
// against, building it first if the genomic FASTA is here and the index is
// not. Neither being present is not an error: hgvsg then stays as the query
// wrote it, which is what every release before this one did.
func loadGenomeReference(logger *zap.Logger, assembly string) *genomeref.Store {
	cacheDir := DefaultGENCODEPath(assembly)
	if cacheDir == "" {
		return nil
	}
	path := filepath.Join(cacheDir, genomeref.FileName)

	store, err := genomeref.Open(path)
	if err != nil {
		fasta := findGenomeFASTA(rawDirForCache(cacheDir))
		if fasta == "" {
			logger.Info("no genomic FASTA and no reference index: hgvsg will not be renormalised",
				zap.String("looked for", path))
			return nil
		}
		logger.Info("building reference index (one off, a few minutes)", zap.String("from", fasta))
		start := time.Now()
		if err := genomeref.Build(fasta, path, wantedChromosome, cache.StreamGenomeFASTA); err != nil {
			logger.Warn("could not build the reference index; hgvsg will not be renormalised",
				zap.Error(err))
			return nil
		}
		logger.Info("built reference index", zap.Duration("elapsed", time.Since(start)))
		if store, err = genomeref.Open(path); err != nil {
			logger.Warn("could not open the reference index just built", zap.Error(err))
			return nil
		}
	}
	logger.Info("loaded reference genome",
		zap.String("path", path), zap.Int("chromosomes", store.Chromosomes()))
	return store
}
