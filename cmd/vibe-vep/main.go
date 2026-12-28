// Package main provides the vibe-vep command-line tool.
package main

import (
	"fmt"
	"os"
	"path/filepath"
	"strings"
	"time"

	"go.uber.org/zap"
	"go.uber.org/zap/zapcore"

	"github.com/inodb/vibe-vep/internal/annotate"
	"github.com/inodb/vibe-vep/internal/cache"
	"github.com/inodb/vibe-vep/internal/datasource/ensemblpred"
	"github.com/inodb/vibe-vep/internal/datasource/gnomad"
	"github.com/inodb/vibe-vep/internal/datasource/hotspots"
	"github.com/inodb/vibe-vep/internal/datasource/oncokb"
	"github.com/inodb/vibe-vep/internal/datasource/refseq"
	"github.com/inodb/vibe-vep/internal/duckdb"
	"github.com/inodb/vibe-vep/internal/genomicindex"
	"github.com/spf13/cobra"
	"github.com/spf13/viper"
)

// Exit codes
const (
	ExitSuccess = 0
	ExitError   = 1
)

// Version information (set at build time)
var (
	version = "dev"
	commit  = "none"
	date    = "unknown"
)

// isColorTerminal returns true if stdout appears to be a color-capable terminal.
func isColorTerminal() bool {
	if os.Getenv("NO_COLOR") != "" {
		return false
	}
	fi, err := os.Stdout.Stat()
	if err != nil {
		return false
	}
	return fi.Mode()&os.ModeCharDevice != 0
}

func banner() string {
	const plain = "\n" +
		"  ██╗   ██╗██╗██████╗ ███████╗    ██╗   ██╗███████╗██████╗ \n" +
		"  ██║   ██║██║██╔══██╗██╔════╝    ██║   ██║██╔════╝██╔══██╗\n" +
		"  ██║   ██║██║██████╔╝█████╗      ██║   ██║█████╗  ██████╔╝\n" +
		"  ╚██╗ ██╔╝██║██╔══██╗██╔══╝     ╚██╗ ██╔╝██╔══╝  ██╔═══╝ \n" +
		"   ╚████╔╝ ██║██████╔╝███████╗    ╚████╔╝ ███████╗██║     \n" +
		"    ╚═══╝  ╚═╝╚═════╝ ╚══════╝    ╚═══╝  ╚══════╝╚═╝     \n" +
		"\n" +
		"  Variant Effect Predictor and Annotator for Oncology.\n" +
		"  Combines Ensembl VEP, Genome Nexus, and other annotation tools into one binary."

	if !isColorTerminal() {
		return plain
	}

	return "\n" +
		"\033[96m  ██╗   ██╗██╗██████╗ ███████╗    ██╗   ██╗███████╗██████╗ \n" +
		"\033[36m  ██║   ██║██║██╔══██╗██╔════╝    ██║   ██║██╔════╝██╔══██╗\n" +
		"\033[94m  ██║   ██║██║██████╔╝█████╗      ██║   ██║█████╗  ██████╔╝\n" +
		"\033[34m  ╚██╗ ██╔╝██║██╔══██╗██╔══╝     ╚██╗ ██╔╝██╔══╝  ██╔═══╝ \n" +
		"\033[95m   ╚████╔╝ ██║██████╔╝███████╗    ╚████╔╝ ███████╗██║     \n" +
		"\033[35m    ╚═══╝  ╚═╝╚═════╝ ╚══════╝    ╚═══╝  ╚══════╝╚═╝     \n" +
		"\033[0m\n" +
		"\033[2m  Variant Effect Predictor and Annotator for Oncology.\n" +
		"  Combines Ensembl VEP, Genome Nexus, and other annotation tools into one binary.\033[0m"
}

func newRootCmd() *cobra.Command {
	var (
		verbose    bool
		configFile string
	)

	rootCmd := &cobra.Command{
		Use:     "vibe-vep",
		Short:   "Variant Effect Predictor",
		Long:    banner(),
		Version: fmt.Sprintf("%s (%s) built %s", version, commit, date),
		PersistentPreRunE: func(cmd *cobra.Command, args []string) error {
			return initConfig(configFile)
		},
	}

	rootCmd.PersistentFlags().BoolVar(&verbose, "verbose", false, "Enable debug-level logging")
	rootCmd.PersistentFlags().StringVar(&configFile, "config", "", "Config file (default: $HOME/.vibe-vep.yaml)")

	rootCmd.AddCommand(newAnnotateCmd(&verbose))
	rootCmd.AddCommand(newCleanCmd())
	rootCmd.AddCommand(newCompareCmd())
	rootCmd.AddCommand(newConfigCmd())
	rootCmd.AddCommand(newConvertCmd(&verbose))
	rootCmd.AddCommand(newDownloadCmd(&verbose))
	rootCmd.AddCommand(newExportCmd(&verbose))
	rootCmd.AddCommand(newPrepareCmd(&verbose))
	rootCmd.AddCommand(newServeCmd(&verbose))
	rootCmd.AddCommand(newVersionCmd(&verbose))

	return rootCmd
}

// initConfig reads in config file and ENV variables if set.
func initConfig(configFile string) error {
	if configFile != "" {
		viper.SetConfigFile(configFile)
	} else {
		home, err := os.UserHomeDir()
		if err == nil {
			viper.AddConfigPath(home)
		}
		viper.AddConfigPath(".")
		viper.SetConfigName(".vibe-vep")
		viper.SetConfigType("yaml")
	}

	viper.SetEnvPrefix("VIBE_VEP")
	viper.AutomaticEnv()
	viper.SetEnvKeyReplacer(strings.NewReplacer("-", "_", ".", "_"))

	// Read config file if it exists (not an error if missing)
	if err := viper.ReadInConfig(); err != nil {
		if _, ok := err.(viper.ConfigFileNotFoundError); !ok {
			return fmt.Errorf("reading config file: %w", err)
		}
	}
	return nil
}

// newLogger creates a zap logger for the CLI. In verbose mode it logs at DEBUG
// level; otherwise at INFO level.
func newLogger(verbose bool) (*zap.Logger, error) {
	cfg := zap.NewDevelopmentConfig()
	cfg.EncoderConfig.EncodeLevel = zapcore.CapitalColorLevelEncoder
	cfg.DisableStacktrace = true
	if !verbose {
		cfg.Level.SetLevel(zap.InfoLevel)
	}
	return cfg.Build()
}

func main() {
	if err := newRootCmd().Execute(); err != nil {
		os.Exit(ExitError)
	}
}

func addCacheFlags(cmd *cobra.Command) {
	cmd.Flags().Bool("no-cache", false, "Skip transcript cache, always load from GTF/FASTA")
	cmd.Flags().Bool("clear-cache", false, "Clear and rebuild transcript and variant caches")
}

// addAnnotateFlags adds annotation-related flags that are shared across the
// annotate subcommands (maf, vcf, variant, stream) and other commands that
// invoke the annotator (serve, convert, export).
func addAnnotateFlags(cmd *cobra.Command) {
	cmd.Flags().Int64("distance", annotate.DefaultDistance,
		"Upstream/downstream padding in bp for transcript lookup. Variants "+
			"within this distance of a transcript body are annotated as "+
			"upstream_gene_variant or downstream_gene_variant instead of "+
			"intergenic. Matches Ensembl VEP's --distance flag.")
}

// configuredDistance returns the annotator distance from viper, clamping
// negative values to 0.
func configuredDistance() int64 {
	if !viper.IsSet("distance") {
		return annotate.DefaultDistance
	}
	d := viper.GetInt64("distance")
	if d < 0 {
		d = 0
	}
	return d
}

// cacheResult holds the loaded transcript cache and optional DuckDB variant store.
type cacheResult struct {
	cache   *cache.Cache
	store   *duckdb.Store // variant cache (DuckDB), nil if --no-cache
	sources []annotate.AnnotationSource
}

// closeSources closes any sources that implement io.Closer (e.g. GenomicSource).
func (cr *cacheResult) closeSources() {
	for _, src := range cr.sources {
		if gs, ok := src.(*genomicindex.GenomicSource); ok {
			gs.Store().Close()
		}
		if ep, ok := src.(*ensemblpred.Source); ok {
			ep.Store().Close()
		}
	}
}

// normalizeAssembly validates and normalizes the assembly name.
// Accepts GRCh37, GRCh38 (canonical) and common aliases hg19, hg38.
func normalizeAssembly(assembly string) (string, error) {
	switch strings.ToLower(assembly) {
	case "grch38", "hg38":
		return "GRCh38", nil
	case "grch37", "hg19":
		return "GRCh37", nil
	default:
		return "", fmt.Errorf("unsupported assembly %q (use GRCh37 or GRCh38)", assembly)
	}
}

// loadCache loads transcripts using gob transcript cache, and opens DuckDB for variant cache.
func loadCache(logger *zap.Logger, assembly string, noCache, clearCache bool) (*cacheResult, error) {
	var err error
	assembly, err = normalizeAssembly(assembly)
	if err != nil {
		return nil, err
	}
	gtfPath, fastaPath, canonicalPath, refseqPath, found := FindGENCODEFiles(assembly)

	c := cache.New()
	cacheDir := DefaultGENCODEPath(assembly)
	if cacheDir == "" {
		return nil, fmt.Errorf("cannot determine data directory for %s (set VIBE_VEP_DATA_DIR or HOME)", assembly)
	}

	if found {
		logger.Info("using GENCODE cache",
			zap.String("assembly", assembly),
			zap.String("gtf", gtfPath),
			zap.String("fasta", fastaPath))
	}

	// Fingerprint source files for cache validation
	gtfFP, err1 := duckdb.StatFile(gtfPath)
	fastaFP, err2 := duckdb.StatFile(fastaPath)
	canonicalFP := duckdb.FileFingerprint{}
	if canonicalPath != "" {
		canonicalFP, _ = duckdb.StatFile(canonicalPath)
	}
	refseqFP := duckdb.FileFingerprint{}
	if refseqPath != "" {
		refseqFP, _ = duckdb.StatFile(refseqPath)
	}

	// --- Transcript cache (gob) ---
	transcriptsLoaded := false
	tc := duckdb.NewTranscriptCache(cacheDir)

	if noCache || clearCache {
		if clearCache {
			tc.Clear()
			logger.Info("cleared transcript cache")
		}
	} else if err1 == nil && err2 == nil && tc.Valid(gtfFP, fastaFP, canonicalFP, refseqFP) {
		// Raw files present and fingerprints match — load validated cache.
		start := time.Now()
		if err := tc.Load(c); err != nil {
			logger.Warn("transcript cache load failed, falling back to GTF/FASTA (try --clear-cache to rebuild)",
				zap.Error(err))
		} else {
			logger.Info("loaded transcript cache",
				zap.Int("count", c.TranscriptCount()),
				zap.Duration("elapsed", time.Since(start)))
			transcriptsLoaded = true
		}
	} else if !found || err1 != nil || err2 != nil {
		// Raw files missing (e.g. Docker image after clean) — load gob cache without validation.
		start := time.Now()
		if err := tc.Load(c); err == nil && c.TranscriptCount() > 0 {
			logger.Info("loaded transcript cache (raw files not present, skipping validation)",
				zap.Int("count", c.TranscriptCount()),
				zap.Duration("elapsed", time.Since(start)))
			transcriptsLoaded = true
		}
	}

	if !transcriptsLoaded {
		if !found {
			return nil, fmt.Errorf("no GENCODE data or transcript cache found for %s\nHint: Download with: vibe-vep download --assembly %s", assembly, assembly)
		}
		// Load from GTF/FASTA
		if err := loadFromGTFFASTA(logger, c, gtfPath, fastaPath, canonicalPath, refseqPath); err != nil {
			return nil, err
		}

		// Write transcript cache for next time
		if !noCache && err1 == nil && err2 == nil {
			start := time.Now()
			if err := tc.Write(c, gtfFP, fastaFP, canonicalFP, refseqFP); err != nil {
				logger.Warn("could not write transcript cache", zap.Error(err))
			} else {
				logger.Info("wrote transcript cache",
					zap.Int("count", c.TranscriptCount()),
					zap.Duration("elapsed", time.Since(start)))
			}
		}
	}

	// Build interval tree index for O(log n) transcript lookup
	{
		start := time.Now()
		c.BuildIndex()
		logger.Debug("built interval tree index", zap.Duration("elapsed", time.Since(start)))
	}

	// --- Variant cache (DuckDB) ---
	if noCache {
		return &cacheResult{cache: c}, nil
	}

	cr := &cacheResult{cache: c}

	// --- Build annotation sources (before DuckDB, so they load even if DuckDB fails) ---
	cr.sources = buildSources(logger, cacheDir, assembly)

	// --- Variant cache (DuckDB) ---
	dbPath := filepath.Join(cacheDir, "variant_cache.duckdb")
	store, err := duckdb.Open(dbPath)
	if err != nil {
		logger.Warn("could not open variant cache (try --clear-cache or delete "+dbPath+")",
			zap.Error(err))
	} else {
		// Clear variant cache when transcripts changed (annotations depend on transcript data)
		if clearCache || !transcriptsLoaded {
			if err := store.ClearVariantResults(); err != nil {
				logger.Warn("could not clear variant cache", zap.Error(err))
			} else if clearCache {
				logger.Info("cleared variant cache")
			}
		}
		cr.store = store
	}

	if len(cr.sources) > 0 {
		names := make([]string, len(cr.sources))
		for i, s := range cr.sources {
			names[i] = s.Name()
		}
		logger.Info("annotation sources loaded", zap.Strings("sources", names))
	}

	return cr, nil
}

// buildSources creates annotation sources from config.
// isGRCh37 reports whether an assembly name is GRCh37, whatever case it is
// written in. normalizeAssembly returns "GRCh37", so comparing against a
// lowercase literal silently never matches -- which is how SIGNAL, the one
// GRCh37-only source, came to be skipped on the assembly it exists for.
// resolveHotspotsPath finds the cancer hotspots table: the configured path if
// there is one, otherwise the copy sitting with the other downloaded data.
func resolveHotspotsPath(cacheDir string) string {
	if p := viper.GetString("annotations.hotspots"); p != "" {
		return p
	}
	p := filepath.Join(rawDirForCache(cacheDir), HotspotsFileName)
	if _, err := os.Stat(p); err != nil {
		return ""
	}
	return p
}

func isGRCh37(assembly string) bool {
	return strings.EqualFold(assembly, "GRCh37")
}

func buildSources(logger *zap.Logger, cacheDir, assembly string) []annotate.AnnotationSource {
	var sources []annotate.AnnotationSource

	// OncoKB cancer gene list
	if cglPath := viper.GetString("oncokb.cancer-gene-list"); cglPath != "" {
		cgl, err := oncokb.LoadCancerGeneList(cglPath)
		if err != nil {
			logger.Warn("could not load cancer gene list (check oncokb.cancer-gene-list path in config)",
				zap.String("path", cglPath), zap.Error(err))
		} else {
			logger.Info("loaded cancer gene list", zap.Int("genes", len(cgl)))
			sources = append(sources, oncokb.NewSource(cgl))
		}
	}

	// Unified genomic index (AlphaMissense + ClinVar + SIGNAL + gnomAD + dbSNP)
	if needGenomicIndex(assembly) {
		gs, err := loadGenomicIndex(logger, cacheDir, assembly)
		if err != nil {
			logger.Warn("could not load genomic index (try: vibe-vep prepare --assembly "+assembly+")",
				zap.Error(err))
		} else {
			sources = append(sources, gs)
		}
	}

	// Cancer Hotspots. The configured path wins; otherwise the downloaded
	// table is used, so the source needs no configuration to work.
	if hotspotsPath := resolveHotspotsPath(cacheDir); hotspotsPath != "" {
		store, err := hotspots.Load(hotspotsPath)
		if err != nil {
			logger.Warn("could not load hotspots data (check annotations.hotspots path in config)",
				zap.String("path", hotspotsPath), zap.Error(err))
		} else {
			logger.Info("loaded cancer hotspots", zap.Int("transcripts", store.TranscriptCount()), zap.Int("hotspots", store.HotspotCount()))
			sources = append(sources, hotspots.NewSource(store))
		}
	}

	// Ensembl SIFT/PolyPhen-2 predictions (protein-level)
	if viper.GetBool("annotations.sift") || viper.GetBool("annotations.polyphen") {
		raw := rawDirForCache(cacheDir)
		predDBPath := filepath.Join(cacheDir, EnsemblPredDBName)
		predSources := ensemblpred.BuildSources{
			TranslationMD5TSV: filepath.Join(raw, EnsemblTranslationMD5Name),
			PredictionsTSV:    filepath.Join(raw, EnsemblPredictionsName),
		}
		if !ensemblpred.Ready(predDBPath, predSources) {
			// Check if source files exist before trying to build.
			if _, err := os.Stat(predSources.PredictionsTSV); err == nil {
				logger.Info("building Ensembl SIFT/PolyPhen index (this may take several minutes)...")
				start := time.Now()
				if err := ensemblpred.Build(predDBPath, predSources, func(msg string, args ...any) {
					logger.Info(fmt.Sprintf(msg, args...))
				}); err != nil {
					logger.Warn("could not build Ensembl SIFT/PolyPhen index", zap.Error(err))
				} else {
					logger.Info("built Ensembl SIFT/PolyPhen index", zap.Duration("elapsed", time.Since(start)))
				}
			}
		}
		if store, err := ensemblpred.Open(predDBPath); err == nil {
			// Preload all matrices into memory for fast lookups (critical on EFS).
			if n, err := store.Preload(); err != nil {
				logger.Warn("could not preload SIFT/PolyPhen matrices, falling back to SQLite", zap.Error(err))
			} else {
				logger.Info("preloaded SIFT/PolyPhen prediction matrices", zap.Int("matrices", n))
			}
			sources = append(sources, ensemblpred.NewSource(store))
		} else {
			logger.Warn("could not load Ensembl SIFT/PolyPhen predictions (try: vibe-vep download)",
				zap.String("path", predDBPath), zap.Error(err))
		}
	}

	return sources
}

// loadFromGTFFASTA loads transcripts from GENCODE GTF and FASTA files.
func loadFromGTFFASTA(logger *zap.Logger, c *cache.Cache, gtfPath, fastaPath, canonicalPath, refseqPath string) error {
	start := time.Now()
	loader := cache.NewGENCODELoader(gtfPath, fastaPath)

	// Optional: a genomic FASTA sitting beside the GENCODE files supplies the
	// intron flanks (see cache.IntronFlankBases). It is read at prepare time
	// only and never shipped; without it the flanks stay empty and a deletion
	// simply will not 3'-shift across a splice boundary.
	if g := findGenomeFASTA(filepath.Dir(fastaPath)); g != "" {
		logger.Info("loading intron flanks from genome", zap.String("path", g))
		loader.SetGenomePath(g)
	}

	if canonicalPath != "" {
		logger.Info("loading biomart canonicals", zap.String("path", canonicalPath))
		mskOverrides, ensOverrides, entrezMap, err := cache.LoadBiomartCanonicals(canonicalPath)
		if err != nil {
			logger.Warn("could not load biomart canonicals", zap.Error(err))
		} else {
			loader.SetCanonicalOverrides(mskOverrides, ensOverrides)
			loader.SetEntrezGeneIDs(entrezMap)
			logger.Info("loaded biomart canonicals",
				zap.Int("msk", len(mskOverrides)),
				zap.Int("ensembl", len(ensOverrides)),
				zap.Int("entrez", len(entrezMap)))
		}
	}

	// Ensembl's own transcript->RefSeq_mRNA xrefs, when present, take priority
	// over GENCODE's metadata: they are the table VEP itself is built from, and
	// where the two disagree VEP follows Ensembl. On the VEP111 MSK-IMPACT MAF
	// GENCODE's ordering matches 87.33% of rows and this matches 100%.
	// TP53 ENST00000269305 is the clearest case -- GENCODE lists NM_000546.5
	// first, Ensembl lists NM_001126118.1, and VEP reports the latter.
	if ensPath := findEnsemblRefSeq(filepath.Dir(gtfPath)); ensPath != "" {
		refseqPath = ensPath
	}

	if refseqPath != "" {
		logger.Info("loading RefSeq metadata", zap.String("path", refseqPath))
		store, err := refseq.Load(refseqPath)
		if err != nil {
			logger.Warn("could not load RefSeq metadata", zap.Error(err))
		} else {
			loader.SetRefSeqIDs(store.Map())
			logger.Info("loaded RefSeq metadata", zap.Int("transcripts", store.Count()))
		}
	} else {
		logger.Warn("no GENCODE RefSeq metadata found; RefSeq accessions will be empty",
			zap.String("hint", "re-run vibe-vep download to fetch it"))
	}

	if err := loader.Load(c); err != nil {
		return fmt.Errorf("loading GENCODE cache: %w", err)
	}
	logger.Info("loaded transcripts from GTF/FASTA",
		zap.Int("count", c.TranscriptCount()),
		zap.Duration("elapsed", time.Since(start)))
	return nil
}

// rawDirForCache returns the raw/ subdirectory for a cache dir,
// falling back to the cache dir itself for backward compatibility.
func rawDirForCache(cacheDir string) string {
	raw := filepath.Join(cacheDir, "raw")
	if info, err := os.Stat(raw); err == nil && info.IsDir() {
		return raw
	}
	return cacheDir
}

// genomicIndexSources returns the BuildSources config for the given assembly and cache dir.
func genomicIndexSources(cacheDir, assembly string) genomicindex.BuildSources {
	raw := rawDirForCache(cacheDir)
	bs := genomicindex.BuildSources{
		AlphaMissenseTSV: filepath.Join(raw, AlphaMissenseFileName(assembly)),
		ClinVarVCF:       filepath.Join(raw, ClinVarFileName),
		SignalTSV:        filepath.Join(raw, SignalFileName),
		GnomadVCF:        filepath.Join(raw, GnomadFileName(assembly)),
		GnomadVersion:    gnomadVersionForAssembly(assembly),
		DbSnpVCF:         filepath.Join(raw, DbSnpFileName),
	}
	return bs
}

// gnomadVersionForAssembly returns the gnomAD version for the given assembly.
func gnomadVersionForAssembly(assembly string) string {
	if strings.EqualFold(assembly, "GRCh37") {
		return gnomad.VersionGRCh37
	}
	return gnomad.VersionGRCh38
}

// genomicIndexPath returns the path to the unified SQLite genomic index.
func genomicIndexPath(cacheDir string) string {
	return filepath.Join(cacheDir, "genomic_annotations.sqlite")
}

// needGenomicIndex reports whether any of the sources that live in the
// genomic index is switched on. All of them are optional and off by default,
// so an install with none of them wants no index at all -- which is not the
// same as an index that could not be built, and must not be reported as one.
func needGenomicIndex(assembly string) bool {
	return viper.GetBool("annotations.alphamissense") ||
		viper.GetBool("annotations.clinvar") ||
		(viper.GetBool("annotations.signal") && isGRCh37(assembly)) ||
		viper.GetBool("annotations.gnomad") ||
		viper.GetBool("annotations.dbsnp")
}

// loadGenomicIndex opens (or builds) the unified genomic annotation index.
func loadGenomicIndex(logger *zap.Logger, cacheDir, assembly string) (*genomicindex.GenomicSource, error) {
	dbPath := genomicIndexPath(cacheDir)
	bs := genomicIndexSources(cacheDir, assembly)

	if !genomicindex.Ready(dbPath, bs) {
		logger.Info("building genomic index (this may take several minutes)...")
		start := time.Now()
		if err := genomicindex.Build(dbPath, bs, func(msg string, args ...any) {
			logger.Info(fmt.Sprintf(msg, args...))
		}); err != nil {
			return nil, fmt.Errorf("build genomic index: %w\nHint: ensure source data files exist in %s (run: vibe-vep download --assembly %s)", err, cacheDir, assembly)
		}
		logger.Info("built genomic index", zap.Duration("elapsed", time.Since(start)))
	} else {
		logger.Info("genomic index up to date")
	}

	store, err := genomicindex.Open(dbPath)
	if err != nil {
		return nil, fmt.Errorf("open genomic index: %w", err)
	}

	return genomicindex.NewSource(store, "1.0"), nil
}

// findEnsemblRefSeq locates the Ensembl transcript->RefSeq_mRNA mapping derived
// from the GRCh37 core database, if it has been fetched. See scripts/ for how it
// is built from Ensembl's MySQL dumps.
func findEnsemblRefSeq(dir string) string {
	for _, pat := range []string{"ensembl_refseq_mrna.*.tsv.gz", "ensembl_refseq_mrna.tsv.gz"} {
		if m, err := filepath.Glob(filepath.Join(dir, pat)); err == nil && len(m) > 0 {
			return m[0]
		}
	}
	return ""
}

// findGenomeFASTA locates an optional genomic FASTA next to the GENCODE files.
func findGenomeFASTA(dir string) string {
	for _, pat := range []string{"*.genome.fa.gz", "*.dna.primary_assembly.fa.gz", "*.genome.fa"} {
		if m, err := filepath.Glob(filepath.Join(dir, pat)); err == nil && len(m) > 0 {
			return m[0]
		}
	}
	return ""
}
