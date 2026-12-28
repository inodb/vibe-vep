package main

import (
	"crypto/sha256"
	"encoding/hex"
	"errors"
	"fmt"
	"github.com/inodb/vibe-vep/internal/datasource/ensemblgenes"
	"github.com/inodb/vibe-vep/internal/datasource/ensemblmirna"
	"io"
	"net/http"
	"os"
	"path/filepath"
	"sort"
	"strings"
	"time"

	"go.uber.org/zap"

	"github.com/inodb/vibe-vep/internal/cache"
	"github.com/spf13/cobra"
	"github.com/spf13/viper"
)

// GENCODE ↔ Ensembl version mapping.
//
// Each GENCODE release corresponds to a specific Ensembl release since GENCODE
// gene models are produced by the Ensembl annotation team. This mapping is used
// to download matching Ensembl data (variation predictions, etc.).
//
// Reference: https://www.gencodegenes.org/human/releases.html
var gencodeEnsemblMap = map[string]int{
	"v45": 111, // Jul 2023
	"v46": 112, // May 2024
	"v47": 113, // Aug 2024
	"v19": 75,  // GRCh37 native (Dec 2013)
}

// GENCODE FTP base URL and per-assembly versions.
const (
	gencodeBase = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human"

	// GencodeVersionGRCh38 is the GENCODE release for GRCh38.
	GencodeVersionGRCh38 = "v45"

	// GencodeVersionGRCh37 is the native GENCODE release for GRCh37.
	GencodeVersionGRCh37 = "v19"
)

// EnsemblReleaseForAssembly returns the Ensembl release number matching
// the GENCODE version used for the given assembly.
func EnsemblReleaseForAssembly(assembly string) int {
	ver := GencodeVersionForAssembly(assembly)
	if rel, ok := gencodeEnsemblMap[ver]; ok {
		return rel
	}
	return 111 // fallback
}

// GencodeVersionForAssembly returns the GENCODE version for the given assembly.
func GencodeVersionForAssembly(assembly string) string {
	if strings.EqualFold(assembly, "GRCh37") {
		return GencodeVersionGRCh37
	}
	return GencodeVersionGRCh38
}

// getGENCODEURLs returns the GTF, FASTA and RefSeq-metadata URLs for the
// given assembly. GRCh37 uses native GENCODE v19 (not liftover), GRCh38 uses
// GENCODE v45.
func getGENCODEURLs(assembly string) (gtfURL, fastaURL, refseqURL string) {
	ver := GencodeVersionForAssembly(assembly)
	release := strings.TrimPrefix(ver, "v")
	base := fmt.Sprintf("%s/release_%s", gencodeBase, release)

	gtfURL = fmt.Sprintf("%s/gencode.%s.annotation.gtf.gz", base, ver)
	fastaURL = fmt.Sprintf("%s/gencode.%s.pc_transcripts.fa.gz", base, ver)
	refseqURL = fmt.Sprintf("%s/%s", base, GencodeRefSeqFileName(assembly))
	return
}

// GencodeRefSeqFileName returns the GENCODE metadata.RefSeq filename for the
// given assembly. The file maps versioned Ensembl transcript IDs to versioned
// RefSeq accessions and is what populates VEP's refseq_transcript_ids.
func GencodeRefSeqFileName(assembly string) string {
	return fmt.Sprintf("gencode.%s.metadata.RefSeq.gz", GencodeVersionForAssembly(assembly))
}

// genomeFASTAName returns the soft-masked primary assembly FASTA GENCODE
// ships beside each release. The patch level is part of the filename and does
// not follow from the release number, so it is spelled out per assembly.
func genomeFASTAName(assembly string) string {
	if strings.EqualFold(assembly, "GRCh37") {
		return "GRCh37.p13.genome.fa.gz"
	}
	return "GRCh38.p14.genome.fa.gz"
}

// getGenomeFASTAURL returns the URL of the whole-genome FASTA. vibe-vep reads
// it for intron flanking sequence and to renormalise hgvsg the way HGVS
// requires; without it those two degrade quietly, which is why it is part of
// the default download rather than an opt-in source.
func getGenomeFASTAURL(assembly string) string {
	release := strings.TrimPrefix(GencodeVersionForAssembly(assembly), "v")
	return fmt.Sprintf("%s/release_%s/%s", gencodeBase, release, genomeFASTAName(assembly))
}

func newDownloadCmd(verbose *bool) *cobra.Command {
	var (
		assembly   string
		outputDir  string
		gtfOnly    bool
		skipGenome bool
	)

	cmd := &cobra.Command{
		Use:   "download",
		Short: "Download GENCODE and annotation source data files",
		Long: `Download GENCODE annotation files and optional annotation source data.

Core files (always downloaded):
  GENCODE GTF + FASTA transcripts, the genome reference (~805 MB),
  canonical transcript overrides, GENCODE transcript -> RefSeq metadata

Optional annotation sources (enabled via config):
  annotations.alphamissense  AlphaMissense pathogenicity scores (~643 MB)
  annotations.clinvar        ClinVar clinical significance (~182 MB)
  annotations.gnomad         gnomAD allele frequencies (~17 GB)
  annotations.sift           SIFT predictions via Ensembl (~4.1 GB, shared with polyphen)
  annotations.polyphen       PolyPhen-2 predictions via Ensembl (~4.1 GB, shared with sift)
  annotations.dbsnp          dbSNP RS identifiers (~17 GB)`,
		Example: `  # Download GRCh38 annotations (default)
  vibe-vep download

  # Download GRCh37 annotations
  vibe-vep download --assembly GRCh37

  # Enable and download SIFT + PolyPhen-2
  vibe-vep config set annotations.sift true
  vibe-vep config set annotations.polyphen true
  vibe-vep download`,
		Args: cobra.NoArgs,
		RunE: func(cmd *cobra.Command, args []string) error {
			logger, err := newLogger(*verbose)
			if err != nil {
				return fmt.Errorf("creating logger: %w", err)
			}
			defer logger.Sync()
			return runDownload(logger, assembly, outputDir, gtfOnly, skipGenome)
		},
	}

	cmd.Flags().StringVar(&assembly, "assembly", "GRCh38", "Genome assembly: GRCh37 or GRCh38")
	cmd.Flags().StringVar(&outputDir, "output", "", "Output directory (default: ~/.vibe-vep/)")
	cmd.Flags().BoolVar(&gtfOnly, "gtf-only", false, "Only download GTF annotations (skip FASTA sequences)")
	cmd.Flags().BoolVar(&skipGenome, "skip-genome", false, "Skip the ~805 MB genome reference (hgvsg is then left unnormalised)")

	return cmd
}

func runDownload(logger *zap.Logger, assembly, outputDir string, gtfOnly, skipGenome bool) error {
	var err error
	assembly, err = normalizeAssembly(assembly)
	if err != nil {
		return err
	}

	// Determine output directory
	if outputDir == "" {
		outputDir = DataDir()
		if outputDir == "" {
			return fmt.Errorf("cannot determine data directory (set VIBE_VEP_DATA_DIR or HOME)")
		}
	}

	// Raw downloads go into {assembly}/raw/
	assemblyLower := strings.ToLower(assembly)
	assemblyDir := filepath.Join(outputDir, assemblyLower)
	rawDir := filepath.Join(assemblyDir, "raw")

	if err := os.MkdirAll(rawDir, 0755); err != nil {
		return fmt.Errorf("cannot create directory %s: %w", rawDir, err)
	}

	gtfURL, fastaURL, refseqURL := getGENCODEURLs(assembly)

	fmt.Printf("Downloading GENCODE %s annotations for %s...\n", GencodeVersionForAssembly(assembly), assembly)
	fmt.Printf("Destination: %s\n\n", rawDir)

	// checksums collects sha256 → filename for the checksum manifest.
	checksums := map[string]string{}
	addChecksum := func(path, sum string) {
		if sum != "" {
			checksums[filepath.Base(path)] = sum
		}
	}

	// Download GTF
	gtfFile := filepath.Join(rawDir, filepath.Base(gtfURL))
	sum, err := downloadFile(gtfURL, gtfFile)
	if err != nil {
		return fmt.Errorf("downloading GTF: %w", err)
	}
	addChecksum(gtfFile, sum)

	// Download FASTA (unless gtf-only)
	if !gtfOnly {
		fastaFile := filepath.Join(rawDir, filepath.Base(fastaURL))
		sum, err := downloadFile(fastaURL, fastaFile)
		if err != nil {
			return fmt.Errorf("downloading FASTA: %w", err)
		}
		addChecksum(fastaFile, sum)
	}

	// Download the whole-genome FASTA. It is the largest core file at ~805 MB,
	// and skipping it is supported, but an install without it reports hgvsg
	// where the query put the change rather than where HGVS requires it.
	if !gtfOnly && !skipGenome {
		fmt.Printf("\nDownloading genome reference (~805 MB)...\n")
		genomeURL := getGenomeFASTAURL(assembly)
		genomeFile := filepath.Join(rawDir, genomeFASTAName(assembly))
		if sum, err := downloadFile(genomeURL, genomeFile); err != nil {
			logger.Warn("could not download the genome reference: hgvsg will not be renormalised and intron flanks will be missing",
				zap.String("url", genomeURL), zap.Error(err))
		} else {
			addChecksum(genomeFile, sum)
		}
	}

	// Download Genome Nexus canonical transcript overrides
	canonicalURL := cache.CanonicalFileURL(assembly)
	canonicalFile := filepath.Join(rawDir, cache.CanonicalFileName())
	if sum, err := downloadFile(canonicalURL, canonicalFile); err != nil {
		logger.Warn("could not download canonical transcript overrides", zap.Error(err))
	} else {
		addChecksum(canonicalFile, sum)
	}

	// Download GENCODE transcript -> RefSeq accession mapping. Small (<1 MB)
	// and from the same GENCODE release as the GTF, so the transcript
	// versions join exactly. Missing data only means an empty RefSeq column.
	refseqFile := filepath.Join(rawDir, GencodeRefSeqFileName(assembly))
	if sum, err := downloadFile(refseqURL, refseqFile); err != nil {
		logger.Warn("could not download GENCODE RefSeq metadata", zap.Error(err))
	} else {
		addChecksum(refseqFile, sum)
	}

	// Download AlphaMissense data if enabled in config
	if viper.GetBool("annotations.alphamissense") {
		amURL := getAlphaMissenseURL(assembly)
		amFile := filepath.Join(rawDir, filepath.Base(amURL))
		fmt.Printf("\nAlphaMissense annotation enabled in config, downloading...\n")
		if sum, err := downloadFile(amURL, amFile); err != nil {
			logger.Warn("could not download AlphaMissense data", zap.Error(err))
		} else {
			addChecksum(amFile, sum)
		}
	}

	// Download ClinVar data if enabled in config
	if viper.GetBool("annotations.clinvar") {
		cvURL := getClinVarURL(assembly)
		cvFile := filepath.Join(rawDir, ClinVarFileName)
		fmt.Printf("\nClinVar annotation enabled in config, downloading...\n")
		if sum, err := downloadFile(cvURL, cvFile); err != nil {
			logger.Warn("could not download ClinVar data", zap.Error(err))
		} else {
			addChecksum(cvFile, sum)
		}
	}

	// Download gnomAD data if enabled in config
	if viper.GetBool("annotations.gnomad") {
		gnomadURL := getGnomadURL(assembly)
		gnomadFile := filepath.Join(rawDir, GnomadFileName(assembly))
		fmt.Printf("\ngnomAD annotation enabled in config, downloading...\n")
		if sum, err := downloadFile(gnomadURL, gnomadFile); err != nil {
			logger.Warn("could not download gnomAD data", zap.Error(err))
		} else {
			addChecksum(gnomadFile, sum)
		}
	}

	// Download dbSNP data if enabled in config
	if viper.GetBool("annotations.dbsnp") {
		dbsnpURL := getDbSnpURL(assembly)
		dbsnpFile := filepath.Join(rawDir, DbSnpFileName)
		fmt.Printf("\ndbSNP annotation enabled in config, downloading...\n")
		if sum, err := downloadFile(dbsnpURL, dbsnpFile); err != nil {
			logger.Warn("could not download dbSNP data", zap.Error(err))
		} else {
			addChecksum(dbsnpFile, sum)
		}
	}

	// Download Ensembl SIFT/PolyPhen prediction data if enabled in config
	if viper.GetBool("annotations.sift") || viper.GetBool("annotations.polyphen") {
		baseURL := getEnsemblVariationBaseURL(assembly)
		fmt.Printf("\nSIFT/PolyPhen annotation enabled in config, downloading Ensembl prediction data...\n")
		md5File := filepath.Join(rawDir, EnsemblTranslationMD5Name)
		if sum, err := downloadFile(baseURL+"/"+EnsemblTranslationMD5Name, md5File); err != nil {
			logger.Warn("could not download Ensembl translation MD5 mapping", zap.Error(err))
		} else {
			addChecksum(md5File, sum)
		}
		predFile := filepath.Join(rawDir, EnsemblPredictionsName)
		if sum, err := downloadFile(baseURL+"/"+EnsemblPredictionsName, predFile); err != nil {
			logger.Warn("could not download Ensembl protein function predictions", zap.Error(err))
		} else {
			addChecksum(predFile, sum)
		}
	}

	// Download PFAM domain data (always, used by frontend lollipop plot)
	{
		pfamAURL, biomartURL := getPfamURLs(assembly)
		fmt.Printf("\nDownloading PFAM domain data...\n")
		pfamAFile := filepath.Join(rawDir, PfamAFileName)
		if sum, err := downloadFile(pfamAURL, pfamAFile); err != nil {
			logger.Warn("could not download pfamA.txt", zap.Error(err))
		} else {
			addChecksum(pfamAFile, sum)
		}
		biomartFile := filepath.Join(rawDir, PfamBiomartFileName)
		if sum, err := downloadFile(biomartURL, biomartFile); err != nil {
			logger.Warn("could not download ensembl_biomart_pfam.txt", zap.Error(err))
		} else {
			addChecksum(biomartFile, sum)
		}
	}

	// Download the gene table of the Ensembl release the VEP cache was built
	// from. VEP reports gene_symbol and hgnc_id from there, not from HGNC,
	// and the two drift as HGNC renames genes. The three core tables are
	// reduced here to one small file and the originals are kept, as every
	// other raw source is.
	{
		geneURL, xrefURL, dbURL := getEnsemblCoreURLs(assembly)
		fmt.Printf("\nDownloading Ensembl gene table...\n")
		geneFile := filepath.Join(rawDir, "gene.txt.gz")
		xrefFile := filepath.Join(rawDir, "xref.txt.gz")
		dbFile := filepath.Join(rawDir, "external_db.txt.gz")
		ok := true
		for url, dest := range map[string]string{geneURL: geneFile, xrefURL: xrefFile, dbURL: dbFile} {
			sum, err := downloadFile(url, dest)
			if err != nil {
				logger.Warn("could not download Ensembl core table",
					zap.String("url", url), zap.Error(err))
				ok = false
				continue
			}
			addChecksum(dest, sum)
		}
		if ok {
			out := filepath.Join(rawDir, EnsemblGeneXrefFileName)
			n, err := ensemblgenes.Reduce(geneFile, xrefFile, dbFile, out)
			if err != nil {
				logger.Warn("could not build the Ensembl gene table", zap.Error(err))
			} else {
				fmt.Printf("  wrote %s (%d genes)\n", EnsemblGeneXrefFileName, n)
				if sum, err := checksumFile(out); err == nil {
					addChecksum(out, sum)
				}
			}
		}
	}

	// Download where the mature products of each microRNA sit along their
	// precursor. VEP reports mature_miRNA_variant only for a variant that
	// touches one; without the coordinates the whole hairpin looks mature.
	{
		transcriptURL, attribURL, attribTypeURL := getEnsemblMiRNAURLs(assembly)
		fmt.Printf("\nDownloading Ensembl mature miRNA coordinates...\n")
		transcriptFile := filepath.Join(rawDir, "transcript.txt.gz")
		attribFile := filepath.Join(rawDir, "transcript_attrib.txt.gz")
		attribTypeFile := filepath.Join(rawDir, "attrib_type.txt.gz")
		ok := true
		for url, dest := range map[string]string{
			transcriptURL: transcriptFile,
			attribURL:     attribFile,
			attribTypeURL: attribTypeFile,
		} {
			sum, err := downloadFile(url, dest)
			if err != nil {
				logger.Warn("could not download Ensembl core table",
					zap.String("url", url), zap.Error(err))
				ok = false
				continue
			}
			addChecksum(dest, sum)
		}
		if ok {
			out := filepath.Join(rawDir, EnsemblMiRNAFileName)
			n, err := ensemblmirna.Reduce(transcriptFile, attribFile, attribTypeFile, out)
			if err != nil {
				logger.Warn("could not build the mature miRNA table", zap.Error(err))
			} else {
				fmt.Printf("  wrote %s (%d transcripts)\n", EnsemblMiRNAFileName, n)
				if sum, err := checksumFile(out); err == nil {
					addChecksum(out, sum)
				}
			}
		}
	}

	// Download PTM data (same file for both assemblies, protein-level data).
	{
		ptmURL := getPtmURL()
		fmt.Printf("\nDownloading PTM data...\n")
		ptmFile := filepath.Join(rawDir, PtmFileName)
		if sum, err := downloadFile(ptmURL, ptmFile); err != nil {
			logger.Warn("could not download PTM data", zap.Error(err))
		} else {
			addChecksum(ptmFile, sum)
		}
	}

	// Download the SIGNAL mutation catalogue if enabled. This is not the
	// frequencies table the annotation path reads: it carries the
	// per-tumour-type counts and the germline calls the /signal endpoints
	// report, which a frequency cannot supply.
	if viper.GetBool("annotations.signal") {
		fmt.Printf("\nDownloading SIGNAL mutation catalogue...\n")
		sigFile := filepath.Join(rawDir, SignalMutationsFileName)
		if sum, err := downloadFile(getSignalMutationsURL(), sigFile); err != nil {
			logger.Warn("could not download SIGNAL mutations", zap.Error(err))
		} else {
			addChecksum(sigFile, sum)
		}
	}

	// Download Mutation Assessor if enabled in config. It is 1.66 GB across
	// four files, and is never unpacked -- the loader reads the gzip.
	if viper.GetBool("annotations.mutation-assessor") {
		fmt.Printf("\nMutation Assessor enabled in config, downloading %d files...\n", len(mutationAssessorURLs()))
		for _, u := range mutationAssessorURLs() {
			maFile := filepath.Join(rawDir, filepath.Base(u))
			if sum, err := downloadFile(u, maFile); err != nil {
				logger.Warn("could not download Mutation Assessor data", zap.String("url", u), zap.Error(err))
			} else {
				addChecksum(maFile, sum)
			}
		}
	}

	// Download the cancer hotspots table. It is small, curated per assembly,
	// and the same file the matching gn-mongo image imports.
	{
		fmt.Printf("\nDownloading cancer hotspots...\n")
		hotspotsFile := filepath.Join(rawDir, HotspotsFileName)
		var lastErr error
		for _, u := range getHotspotsURLs(assembly) {
			sum, err := downloadFile(u, hotspotsFile)
			if err != nil {
				lastErr = err
				continue
			}
			addChecksum(hotspotsFile, sum)
			lastErr = nil
			break
		}
		if lastErr != nil {
			logger.Warn("could not download cancer hotspots", zap.Error(lastErr))
		}
	}

	// Download the Ensembl transcript records. The /ensembl endpoints report
	// CCDS and RefSeq accessions, exon identifiers and Pfam domain ranges,
	// none of which the GENCODE GTF carries, so they come from the same file
	// genome-nexus loads into its ensembl.transcript collection.
	{
		fmt.Printf("\nDownloading Ensembl transcript records...\n")
		txFile := filepath.Join(rawDir, EnsemblTranscriptsFileName)
		if sum, err := downloadFile(getEnsemblTranscriptsURL(assembly), txFile); err != nil {
			logger.Warn("could not download ensembl transcript records", zap.Error(err))
		} else {
			addChecksum(txFile, sum)
		}
	}

	// Download the per-source version table. It names the release of every
	// curated source, and is what /version reports.
	{
		versionFile := filepath.Join(rawDir, "annotation_version.txt")
		if sum, err := downloadFile(getAnnotationVersionURL(assembly), versionFile); err != nil {
			logger.Warn("could not download annotation version table", zap.Error(err))
		} else {
			addChecksum(versionFile, sum)
		}
	}

	// Download the reVUE catalogue (same file for both assemblies: it is
	// keyed by genomic location and transcript, and carries both builds).
	{
		fmt.Printf("\nDownloading reVUE catalogue...\n")
		revueFile := filepath.Join(rawDir, RevueFileName)
		if sum, err := downloadFile(getRevueURL(), revueFile); err != nil {
			logger.Warn("could not download reVUE catalogue", zap.Error(err))
		} else {
			addChecksum(revueFile, sum)
		}
	}

	// Download UniProt transcript mapping.
	{
		uniprotURL := getUniprotMappingURL(assembly)
		fmt.Printf("\nDownloading UniProt transcript mapping...\n")
		uniprotFile := filepath.Join(rawDir, UniprotMappingFileName)
		if sum, err := downloadFile(uniprotURL, uniprotFile); err != nil {
			logger.Warn("could not download UniProt mapping", zap.Error(err))
		} else {
			addChecksum(uniprotFile, sum)
		}
	}

	// Write checksum manifest to assembly dir (not raw/, so it survives clean).
	if len(checksums) > 0 {
		if err := writeChecksums(filepath.Join(assemblyDir, "checksums.sha256"), checksums); err != nil {
			logger.Warn("could not write checksums", zap.Error(err))
		}
	}

	fmt.Printf("\nDownload complete!\n")
	fmt.Printf("To build indexes, run:\n")
	fmt.Printf("  vibe-vep prepare --assembly %s\n", assembly)

	return nil
}

// writeChecksums writes a sha256sum-compatible manifest file.
func writeChecksums(path string, checksums map[string]string) error {
	// Sort by filename for stable output.
	names := make([]string, 0, len(checksums))
	for name := range checksums {
		names = append(names, name)
	}
	sort.Strings(names)

	f, err := os.Create(path)
	if err != nil {
		return err
	}
	defer f.Close()
	for _, name := range names {
		fmt.Fprintf(f, "%s  %s\n", checksums[name], name)
	}
	return nil
}

// downloadFile downloads a file from URL to the destination path with progress,
// computing a SHA-256 checksum along the way. Returns the hex-encoded checksum.
// downloadAttempts is how many times a single file is fetched before giving
// up. The large sources are hundreds of megabytes to several gigabytes over
// public FTP-backed HTTP, and a connection dropped mid-stream is routine: the
// 805 MB genome reference failed at 8% on a first run here.
const downloadAttempts = 5

// httpStatusError is a refusal from the server rather than a broken
// connection. Retrying it only wastes time, and resuming is meaningless.
type httpStatusError struct{ status string }

func (e *httpStatusError) Error() string { return "HTTP error: " + e.status }

// downloadFile fetches url into destPath, resuming a partial download and
// retrying a dropped connection. A file already at destPath is left alone and
// only re-hashed. The partial file is kept between attempts, so a transfer
// interrupted near the end does not start over -- including across runs of
// the download command, since the next one picks up the same .tmp file.
func downloadFile(url, destPath string) (string, error) {
	if info, err := os.Stat(destPath); err == nil {
		fmt.Printf("  %s already exists (%s), skipping\n", filepath.Base(destPath), formatSize(info.Size()))
		return checksumFile(destPath)
	}

	fmt.Printf("  Downloading %s...\n", filepath.Base(destPath))
	tmpPath := destPath + ".tmp"

	var lastErr error
	for attempt := 1; attempt <= downloadAttempts; attempt++ {
		err := fetchInto(url, tmpPath)
		if err == nil {
			if err := os.Rename(tmpPath, destPath); err != nil {
				os.Remove(tmpPath)
				return "", fmt.Errorf("rename file: %w", err)
			}
			sum, err := checksumFile(destPath)
			if err != nil {
				return "", fmt.Errorf("checksum: %w", err)
			}
			info, err := os.Stat(destPath)
			if err != nil {
				return "", fmt.Errorf("stat: %w", err)
			}
			fmt.Printf("    Done: %s (sha256:%s)\n", formatSize(info.Size()), sum[:12])
			return sum, nil
		}

		lastErr = err
		var statusErr *httpStatusError
		if errors.As(err, &statusErr) {
			os.Remove(tmpPath)
			return "", err
		}
		if attempt == downloadAttempts {
			break
		}
		have := int64(0)
		if info, statErr := os.Stat(tmpPath); statErr == nil {
			have = info.Size()
		}
		wait := time.Duration(attempt) * 2 * time.Second
		fmt.Printf("\n    %v; retrying in %v (attempt %d of %d, %s already fetched)\n",
			err, wait, attempt+1, downloadAttempts, formatSize(have))
		time.Sleep(wait)
	}

	return "", fmt.Errorf("download failed after %d attempts: %w", downloadAttempts, lastErr)
}

// fetchInto writes url into tmpPath, continuing from whatever is already
// there. A server that will not honour the range request is not an error: the
// partial file is discarded and the transfer starts again from zero.
func fetchInto(url, tmpPath string) error {
	have := int64(0)
	if info, err := os.Stat(tmpPath); err == nil {
		have = info.Size()
	}

	req, err := http.NewRequest(http.MethodGet, url, nil)
	if err != nil {
		return fmt.Errorf("build request: %w", err)
	}
	if have > 0 {
		req.Header.Set("Range", fmt.Sprintf("bytes=%d-", have))
	}

	client := &http.Client{Timeout: 3 * time.Hour}
	resp, err := client.Do(req)
	if err != nil {
		return fmt.Errorf("HTTP request failed: %w", err)
	}
	defer resp.Body.Close()

	switch {
	case have > 0 && resp.StatusCode == http.StatusRequestedRangeNotSatisfiable:
		// Everything asked for is already on disk.
		return nil
	case have > 0 && resp.StatusCode == http.StatusPartialContent:
		// Continue where the last attempt stopped.
	case resp.StatusCode == http.StatusOK:
		// A fresh transfer, either because nothing was on disk or because the
		// server ignored the range header and is sending the whole file.
		have = 0
	default:
		return &httpStatusError{status: resp.Status}
	}

	flags := os.O_CREATE | os.O_WRONLY
	if have > 0 {
		flags |= os.O_APPEND
	} else {
		flags |= os.O_TRUNC
	}
	f, err := os.OpenFile(tmpPath, flags, 0644)
	if err != nil {
		return fmt.Errorf("create file: %w", err)
	}

	total := int64(0)
	if resp.ContentLength > 0 {
		total = have + resp.ContentLength
	}
	downloaded := have
	pw := &progressWriter{total: total, downloaded: &downloaded, lastPrint: time.Now()}

	_, copyErr := io.Copy(f, io.TeeReader(resp.Body, pw))
	closeErr := f.Close()
	if copyErr != nil {
		// Keep the partial file: the next attempt resumes from it.
		return fmt.Errorf("download interrupted: %w", copyErr)
	}
	if closeErr != nil {
		return fmt.Errorf("close file: %w", closeErr)
	}
	return nil
}

// checksumFile computes the SHA-256 checksum of an existing file.
func checksumFile(path string) (string, error) {
	f, err := os.Open(path)
	if err != nil {
		return "", err
	}
	defer f.Close()
	h := sha256.New()
	if _, err := io.Copy(h, f); err != nil {
		return "", err
	}
	return hex.EncodeToString(h.Sum(nil)), nil
}

// progressWriter tracks download progress.
type progressWriter struct {
	total      int64
	downloaded *int64
	lastPrint  time.Time
}

func (pw *progressWriter) Write(p []byte) (int, error) {
	n := len(p)
	*pw.downloaded += int64(n)

	// Print progress every second
	if time.Since(pw.lastPrint) > time.Second {
		if pw.total > 0 {
			pct := float64(*pw.downloaded) / float64(pw.total) * 100
			fmt.Printf("\r    Progress: %s / %s (%.1f%%)  ",
				formatSize(*pw.downloaded), formatSize(pw.total), pct)
		} else {
			fmt.Printf("\r    Progress: %s  ", formatSize(*pw.downloaded))
		}
		pw.lastPrint = time.Now()
	}

	return n, nil
}

// formatSize formats bytes as human-readable size.
func formatSize(bytes int64) string {
	const unit = 1024
	if bytes < unit {
		return fmt.Sprintf("%d B", bytes)
	}
	div, exp := int64(unit), 0
	for n := bytes / unit; n >= unit; n /= unit {
		div *= unit
		exp++
	}
	return fmt.Sprintf("%.1f %cB", float64(bytes)/float64(div), "KMGTPE"[exp])
}

// Annotation source data file names.
const (
	ClinVarFileName            = "clinvar.vcf.gz"
	SignalFileName             = "signaldb_all_variants_frequencies.txt"
	DbSnpFileName              = "dbsnp.vcf.gz"
	EnsemblPredDBName          = "ensembl_sift_polyphen.sqlite"
	EnsemblTranslationMD5Name  = "translation_md5.txt.gz"
	EnsemblPredictionsName     = "protein_function_predictions.txt.gz"
	PfamAFileName              = "pfamA.txt"
	PfamBiomartFileName        = "ensembl_biomart_pfam.txt"
	PtmFileName                = "ptm.json.gz"
	SignalMutationsFileName    = "signal_mutations.json.gz"
	UniprotMappingFileName     = "enst_to_uniprot_mapping_id.txt"
	CancerGeneListFileName     = "cancerGeneList.tsv"
	RevueFileName              = "VUEs.json"
	HotspotsFileName           = "hotspots_v2_and_3d.txt"
	EnsemblTranscriptsFileName = "ensembl_biomart_transcripts.json.gz"
	EnsemblGeneXrefFileName    = "ensembl_gene_xref.txt"
	EnsemblMiRNAFileName       = "ensembl_mature_mirna.txt"
	EnsemblTranscriptDBName    = "ensembl_transcripts.sqlite"
	SignalMutationDBName       = "signal_mutations.sqlite"
	MutationAssessorDBName     = "mutation_assessor.sqlite"
)

// GnomadFileName returns the expected filename for the given assembly.
func GnomadFileName(assembly string) string {
	return filepath.Base(getGnomadURL(assembly))
}

// getClinVarURL returns the download URL for ClinVar data.
func getClinVarURL(assembly string) string {
	switch strings.ToUpper(assembly) {
	case "GRCH37":
		return "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh37/clinvar.vcf.gz"
	default:
		return "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz"
	}
}

// getAlphaMissenseURL returns the download URL for AlphaMissense data.
func getAlphaMissenseURL(assembly string) string {
	switch strings.ToUpper(assembly) {
	case "GRCH37":
		return "https://storage.googleapis.com/dm_alphamissense/AlphaMissense_hg19.tsv.gz"
	default:
		return "https://storage.googleapis.com/dm_alphamissense/AlphaMissense_hg38.tsv.gz"
	}
}

// AlphaMissenseFileName returns the expected filename for the assembly.
func AlphaMissenseFileName(assembly string) string {
	return filepath.Base(getAlphaMissenseURL(assembly))
}

// ensemblVariationReleaseGRCh37 is the release whose SIFT and PolyPhen tables
// we read for GRCh37.
//
// It is deliberately not EnsemblReleaseForAssembly's answer. That returns 75,
// the release GENCODE v19 came from, and release 75's protein_function_predictions
// is still served -- but its scores are from 2014 and disagree with every
// current Ensembl tool. GRCh37's gene set has been frozen since, so the
// peptides, and therefore the MD5s these tables are keyed by, are identical in
// the releases that followed: release 115 lists the same translation_md5_id for
// BRAF, KRAS, TP53 and PIK3CA as release 75 does. Reading the newer scores for
// the same peptides is what makes vibe-vep agree with grch37.rest.ensembl.org.
const ensemblVariationReleaseGRCh37 = 115

// getEnsemblVariationBaseURL returns the base URL for the Ensembl variation MySQL dump.
// GRCh37's copy lives under the frozen grch37/ tree rather than beside GRCh38's.
func getEnsemblVariationBaseURL(assembly string) string {
	if strings.EqualFold(assembly, "GRCh37") {
		rel := ensemblVariationReleaseGRCh37
		return fmt.Sprintf("https://ftp.ensembl.org/pub/grch37/release-%d/mysql/homo_sapiens_variation_%d_37", rel, rel)
	}
	rel := EnsemblReleaseForAssembly(assembly)
	return fmt.Sprintf("https://ftp.ensembl.org/pub/release-%d/mysql/homo_sapiens_variation_%d_38", rel, rel)
}

// getDbSnpURL returns the download URL for dbSNP VCF.
func getDbSnpURL(assembly string) string {
	switch strings.ToUpper(assembly) {
	case "GRCH37":
		return "https://ftp.ncbi.nih.gov/snp/latest_release/VCF/GCF_000001405.25.gz"
	default:
		return "https://ftp.ncbi.nih.gov/snp/latest_release/VCF/GCF_000001405.40.gz"
	}
}

// getGnomadURL returns the download URL for gnomAD sites VCF.
// GRCh38 uses gnomAD v4.1 (joint genomes+exomes), GRCh37 uses gnomAD v2.1.1 (genomes).
func getGnomadURL(assembly string) string {
	switch strings.ToUpper(assembly) {
	case "GRCH37":
		return "https://storage.googleapis.com/gcp-public-data--gnomad/release/2.1.1/vcf/genomes/gnomad.genomes.r2.1.1.sites.vcf.bgz"
	default:
		return "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/joint/gnomad.joint.v4.1.sites.vcf.bgz"
	}
}

// DataDir returns the base data directory.
// Uses VIBE_VEP_DATA_DIR if set, otherwise defaults to ~/.vibe-vep.
func DataDir() string {
	if dir := os.Getenv("VIBE_VEP_DATA_DIR"); dir != "" {
		return dir
	}
	home, err := os.UserHomeDir()
	if err != nil {
		return ""
	}
	return filepath.Join(home, ".vibe-vep")
}

// DefaultGENCODEPath returns the default path for GENCODE cache files.
func DefaultGENCODEPath(assembly string) string {
	dir := DataDir()
	if dir == "" {
		return ""
	}
	return filepath.Join(dir, strings.ToLower(assembly))
}

// RawDir returns the path to the raw download subdirectory for an assembly.
func RawDir(assembly string) string {
	dir := DefaultGENCODEPath(assembly)
	if dir == "" {
		return ""
	}
	return filepath.Join(dir, "raw")
}

// getPtmURL returns the download URL for PTM data.
func getPtmURL() string {
	return "https://raw.githubusercontent.com/genome-nexus/genome-nexus-importer/master/data/ptm/export/ptm.json.gz"
}

// getSignalMutationsURL returns the SIGNAL mutation catalogue, which is the
// same file for both assemblies: it records a variant by the GRCh37
// coordinates SIGNAL published, and genome-nexus serves it unchanged.
func getSignalMutationsURL() string {
	return "https://raw.githubusercontent.com/genome-nexus/genome-nexus-importer/master/data/signal/export/mutations.json.gz"
}

// getUniprotMappingURL returns the download URL for the UniProt transcript mapping.
func getUniprotMappingURL(assembly string) string {
	const base = "https://raw.githubusercontent.com/genome-nexus/genome-nexus-importer/master/data/uniprot/export"
	switch strings.ToUpper(assembly) {
	case "GRCH37":
		return base + "/grch37_enst_to_uniprot_mapping_id.txt"
	default:
		return base + "/grch38_ensembl95_enst_to_uniprot_mapping_id.txt"
	}
}

// getRevueURL returns the download URL for the reVUE catalogue.
func getRevueURL() string {
	return "https://raw.githubusercontent.com/knowledgesystems/reVUE-data/main/generated/VUEs.json"
}

// importerBundle names the genome-nexus-importer data directory an assembly's
// curated files live in. It is the same naming the gn-mongo images use, so a
// file fetched here is the file that deployment imported.
func importerBundle(assembly string) string {
	if strings.EqualFold(assembly, "GRCh37") {
		return "grch37_ensembl111"
	}
	return "grch38_ensembl95"
}

// importerExportURL returns the URL of a curated file in the importer's export
// directory for an assembly.
func importerExportURL(assembly, filename string) string {
	const base = "https://raw.githubusercontent.com/genome-nexus/genome-nexus-importer/master/data"
	return base + "/" + importerBundle(assembly) + "/export/" + filename
}

// mutationAssessorURLs returns the four files Mutation Assessor is
// distributed as. They are assembly-independent: the predictions are keyed by
// UniProt accession and protein change, not by genomic coordinate.
func mutationAssessorURLs() []string {
	const base = "https://genome-nexus-static-data.s3.us-east-1.amazonaws.com"
	urls := make([]string, 0, 4)
	for i := 1; i <= 4; i++ {
		urls = append(urls, fmt.Sprintf("%s/mutationassessor_v4_%d.tsv.gz", base, i))
	}
	return urls
}

// MutationAssessorFiles returns the downloaded Mutation Assessor files, in
// the order they should be loaded.
func MutationAssessorFiles(rawDir string) []string {
	paths := make([]string, 0, 4)
	for _, u := range mutationAssessorURLs() {
		paths = append(paths, filepath.Join(rawDir, filepath.Base(u)))
	}
	return paths
}

// getHotspotsURLs returns the candidate URLs for the cancer hotspots table,
// most current first. The importer renamed the file when Cancer Hotspots v3
// rows were folded in, and an older importer bundle still carries the old
// name, so both are tried; either way it is saved locally as HotspotsFileName.
func getHotspotsURLs(assembly string) []string {
	return []string{
		importerExportURL(assembly, "hotspots_v2_v3_and_3d.txt"),
		importerExportURL(assembly, HotspotsFileName),
	}
}

// getEnsemblTranscriptsURL returns the download URL for the Ensembl
// transcript records the /ensembl endpoints serve.
func getEnsemblTranscriptsURL(assembly string) string {
	return importerExportURL(assembly, EnsemblTranscriptsFileName)
}

// getAnnotationVersionURL returns the URL of the per-source version table
// genome-nexus serves at /version.
func getAnnotationVersionURL(assembly string) string {
	return importerExportURL(assembly, "annotation_version.txt")
}

// getPfamURLs returns the download URLs for pfamA.txt and ensembl_biomart_pfam.txt.
// Uses genome-nexus-importer repository on GitHub.
func getPfamURLs(assembly string) (pfamAURL, biomartURL string) {
	const base = "https://raw.githubusercontent.com/genome-nexus/genome-nexus-importer/master/data"

	switch strings.ToUpper(assembly) {
	case "GRCH37":
		pfamAURL = base + "/grch37_ensembl92/export/pfamA.txt"
		biomartURL = base + "/grch37_ensembl92/input/ensembl_biomart_pfam.txt"
	default:
		pfamAURL = base + "/grch38_ensembl95/export/pfamA.txt"
		biomartURL = base + "/grch38_ensembl95/input/ensembl_biomart_pfam.txt"
	}
	return
}

// getEnsemblCoreURLs returns the three core tables a release's gene table is
// built from. The GRCh37 copies live under the assembly's own path on the
// Ensembl FTP site and are frozen per release, as the VEP cache is.
func getEnsemblCoreURLs(assembly string) (geneURL, xrefURL, externalDBURL string) {
	base := ensemblCoreBaseURL(assembly)
	return base + "/gene.txt.gz", base + "/xref.txt.gz", base + "/external_db.txt.gz"
}

// getEnsemblMiRNAURLs names the three core tables that between them say where
// the mature product of a microRNA sits along its precursor.
func getEnsemblMiRNAURLs(assembly string) (transcriptURL, attribURL, attribTypeURL string) {
	base := ensemblCoreBaseURL(assembly)
	return base + "/transcript.txt.gz", base + "/transcript_attrib.txt.gz", base + "/attrib_type.txt.gz"
}

// ensemblCoreBaseURL is where the release's own MySQL dumps live. It is the
// release the VEP cache was built from, so what it records is what VEP
// reports.
func ensemblCoreBaseURL(assembly string) string {
	if strings.ToUpper(assembly) != "GRCH37" {
		return "https://ftp.ensembl.org/pub/release-111/mysql/homo_sapiens_core_111_38"
	}
	return "https://ftp.ensembl.org/pub/grch37/release-111/mysql/homo_sapiens_core_111_37"
}

// FindGENCODEFiles looks for GENCODE files in the default location.
// Checks raw/ subdirectory first, falls back to flat layout for backward compatibility.
// Returns gtfPath, fastaPath, canonicalPath, refseqPath, and whether files were found.
// refseqPath is empty for installations that predate the RefSeq metadata download.
func FindGENCODEFiles(assembly string) (gtfPath, fastaPath, canonicalPath, refseqPath string, found bool) {
	dir := DefaultGENCODEPath(assembly)
	if dir == "" {
		return "", "", "", "", false
	}

	// Try raw/ subdirectory first, fall back to flat layout.
	searchDirs := []string{filepath.Join(dir, "raw"), dir}

	for _, d := range searchDirs {
		matches, err := filepath.Glob(filepath.Join(d, "gencode.v*.annotation.gtf.gz"))
		if err != nil || len(matches) == 0 {
			continue
		}
		gtfPath = matches[0]

		matches, err = filepath.Glob(filepath.Join(d, "gencode.v*.pc_transcripts.fa.gz"))
		if err == nil && len(matches) > 0 {
			fastaPath = matches[0]
		}

		cPath := filepath.Join(d, cache.CanonicalFileName())
		if _, err := os.Stat(cPath); err == nil {
			canonicalPath = cPath
		}

		rPath := filepath.Join(d, GencodeRefSeqFileName(assembly))
		if _, err := os.Stat(rPath); err == nil {
			refseqPath = rPath
		}

		return gtfPath, fastaPath, canonicalPath, refseqPath, true
	}

	return "", "", "", "", false
}
