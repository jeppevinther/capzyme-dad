# IGV Web App sessions

`capzyme igv-session` reads completed BigWig outputs and creates an IGV Web App
JSON session. It uses the original mapping FASTA and calls `samtools faidx`
with explicit output paths (requires `samtools faidx --fai-idx`). Mapping,
counting, track generation and statistical
testing are independent steps.

## Export a session

Use a local directory that mirrors the eventual archive layout. Point
`--asset-root` to that directory. The BigWigs stay in place and the new session
directory must be within that root.

```bash
capzyme igv-session \
  --space ncrna \
  --asset-root "$RUN" \
  --reference "$RUN/reference/combined.fa" \
  --tracks-dir "$RUN/bigwigs/rna/rpm" \
  --sample-metadata "$SAMPLES" \
  --bundle-reference \
  --locus 'rna_example:1-80' \
  --track-height 55 \
  --output-dir "$RUN/igv/ncrna"
```

Run it separately with `--space genome`, the exact genomic mapping FASTA, and
the `bigwigs/genome/` outputs. The two commands write `ncrna.session.json` and
`genome.session.json` respectively. `--reference-id` and `--reference-name`
override the reference display settings. `--locus` accepts a known contig or
one-based boundaries within it.

A current CapZyme-DAD BigWig record supplies the track paths, normalization,
recorded checksums and, for FASTA-backed runs, the FASTA digest. Historical
`SAMPLE.plus.bw` and `SAMPLE.minus.bw` outputs are recognized. Size-only
records require `--reference-sha256` from the exact mapping reference recorded
by the analysis. Equal chromosome names and lengths are insufficient to
establish sequence identity.

Every export includes `resolve_igv_url.py` and a short `README.md` with an
upload allowlist. Keep statistical source tables, sample manifests, mapping
logs and other private provenance outside the hosted archive. The export
also writes `reference/FASTA_NAME.fai` and `reference/chrom.sizes`. A
BGZF FASTA additionally gets a `.gzi` and a session `compressedIndexURL`.
`--bundle-reference` explicitly copies a small ncRNA FASTA. For genomic references,
host an existing copy under the archive root or use `--fasta-url`. A staged
FASTA symlink can also mark the intended archive path. Upload the target
file's contents at the symlink's relative path. The latter URL option
can be combined with `--index-url` and `--gzi-url` for prehosted indexes.
Explicit URL overrides are preserved as supplied. Local indexing still
validates the reference dictionary. The command does not download and verify
bytes at external URLs, so those URLs must serve the exact reference and indexes.

`--tracks-dir` can be repeated to show multiple normalizations. Use
`--sample ID` repeatedly or `--strand plus|minus|both` to select tracks.
Tracks are sorted by plus/minus, treatment, biological replicate, then
sample. Same-treatment colors are consistent. To match a particular
CapZymeR palette, supply `--colors` with TSV columns `treatment` and `color`
(CSS names or hex values). Each comparable set within one saved normalization
run shares an autoscale group across its tracks. Raw tracks and supplied
factors without verified context are autoscaled individually. Five-prime
tracks use `windowFunction: "max"` to preserve peaks when zooming out.

### Metadata and historical BigWigs

A sample TSV must have `sample_id` and can contain `treatment` and
`biological_replicate` (or `replicate`). Leading zeros in sample IDs are
preserved. When an existing sheet's `experiment` column identifies
biological replicates, pass `--replicate-column experiment` explicitly. The
session uses metadata recorded with the tracks unless an explicit TSV
supplies them for that sample.

For pre-existing BigWigs without CapZyme-DAD records, use `--track-manifest`
instead of `--tracks-dir`. Its TSV has `sample_id`, `strand` (`plus`,
`minus`, `+`, or `-`), `bigwig` (relative to the manifest or absolute) and
`normalization`. An optional `autoscale_group` declares comparable tracks
of the same normalization. This route uses the `tracks` extra to verify
the actual BigWig header and requires the mapping FASTA checksum. Legacy
BigWigs may omit reference contigs with no signal. Every contig that is
present must match the mapping FASTA by identifier and length.

## Set hosted URLs

Supply `--base-url 'https://archive.example/path/to/run'` during export if the
archive directory URL is already known. Otherwise the session uses
`__CAPZYME_BASE_URL__` for local assets. After placing the assets in ERDA with
the same layout relative to the archive root, make a usable copy:

```bash
python3 "$RUN/igv/ncrna/resolve_igv_url.py" \
  --template "$RUN/igv/ncrna/ncrna.session.json" \
  --base-url 'https://archive.example/path/to/run' \
  --output "$RUN/igv/ncrna/ncrna.hosted.json"
```

The copied resolver needs only Python 3, including on macOS. The equivalent
installed command is `capzyme igv-session resolve`.
Use the directory URL for direct HTTP(S) file access. Files need browser
access with HTTP range support and, for a different origin, an appropriate
CORS policy. The resolver preserves already encoded paths, external URLs
and existing templates. The commands do not upload files. Open the hosted
JSON using the IGV Web App's session loader.

## Add saved differential-enrichment regions

Append `--roi saved/results.tsv` (repeatable) to add named global ROI sets.
The import uses `chromosome` or `chr` and `start` or `position`. CapZymeR
positions are one-based inclusive. A site at position `p` becomes IGV
`[p-1, p)`. If an inclusive `end` is present, the interval is
`[start-1, end)`. Retained rows must fit the session reference. The feature
includes available site IDs, names, strands, fold changes, adjusted p-values
and base means. The display label includes available statistics.

Use `--roi-significant` for saved `hit` flags, `--roi-max-padj`,
`--roi-min-abs-lfc`, `--roi-min-base-mean` and repeatable
`--roi-treatment` to combine filters. These filter saved results without
changing the statistical model or thresholds in the original analysis.

See the IGV.js configuration references for [Reference genome](https://igv.org/doc/igvjs/Reference-Genome/),
[Wig track](https://igv.org/doc/igvjs/tracks/Wig-Track/),
[Regions of Interest](https://igv.org/doc/igvjs/Regions-of-Interest/).

## Acceptance coverage

The ncRNA acceptance case uses archived synthetic BigWigs and a pinned mapping
FASTA. A candidate real cellular ncRNA dataset was excluded because its available
FASTA did not reproduce the saved mapping index. The host-genome acceptance
used existing experimental RPM tracks, with identity checked against the
saved mapping reference. No assets were uploaded for either acceptance test.
