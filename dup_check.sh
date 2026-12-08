#!/usr/bin/env bash
# Duplicate check for every BAM in a folder (default: wt_stages/bam).
# For each BAM it reports:
#   - whether duplicates are FLAGGED (SAM flag 0x400) and what fraction
#   - an independent position-based estimate: fragments with the same chromosome, start, strand and
#     mate position / insert size as another fragment (paired-end: read 1 only, so each pair once;
#     single-end: chromosome, 5' end, strand). Near 0% = duplicates were already removed.
#   - duplicate-related tools in the BAM header (@PG: MarkDuplicates, sambamba markdup,
#     samtools markdup/rmdup, samtools view -F 1024 / 0x400)
#   - a verdict: REMOVED / MARKED (not removed) / NOT DEDUPLICATED
# Only primary, mapped reads are counted (-F 0x904). Symlinks are followed.
#
#   bash dup_check.sh                       # wt_stages/bam
#   bash dup_check.sh /path/to/bam_folder   # any folder
#   THREADS=8 SORTMEM=4G bash dup_check.sh
#
# Output: dup_check.tsv in the BAM folder's parent (or OUTFILE=...), and a table on screen.
set -euo pipefail

PROJ=/data/akhtar/group6/erikson_for_babesh/20261119_project4099_4100_4115_CaT_cpikein
DIR=${1:-$PROJ/wt_stages/bam}
THREADS=${THREADS:-8}
SORTMEM=${SORTMEM:-4G}
OUTFILE=${OUTFILE:-$(cd "$DIR/.." && pwd)/dup_check.tsv}
MAXREADS=${MAXREADS:-0}      # >0: position estimate on the first N fragments only (faster, approximate)

command -v samtools >/dev/null || { echo "ERROR: samtools not in PATH (activate the deepTools/snakePipes env)" >&2; exit 1; }
shopt -s nullglob
BAMS=("$DIR"/*.bam)
[[ ${#BAMS[@]} -gt 0 ]] || { echo "ERROR: no .bam files in $DIR" >&2; exit 1; }
# header without the @PG line samtools adds for this very call (old samtools: drop it by hand)
header() { samtools view -H --no-PG "$1" 2>/dev/null || samtools view -H "$1" | sed '$d'; }
TMPD=$(mktemp -d "${TMPDIR:-/tmp}/dupcheck.XXXXXX")
trap 'rm -rf "$TMPD"' EXIT

printf 'File\tReal path\tLayout\tPrimary mapped\tFlagged dup (0x400)\tFlagged dup %%\tFragments\tPosition dup %%\tHeader @PG dup steps\tVerdict\n' > "$OUTFILE"

for bam in "${BAMS[@]}"; do
  name=$(basename "$bam")
  real=$(readlink -f "$bam")
  echo "== $name" >&2

  # header: duplicate-related programs
  pg=$(header "$bam" | awk -F'\t' '
      function num(x,   n, i, c) {                       # decimal or 0x hex -> number
        if (x ~ /^0[xX]/) { n = 0; x = tolower(substr(x, 3))
          for (i = 1; i <= length(x); i++) { c = index("0123456789abcdef", substr(x, i, 1)); if (!c) break; n = n * 16 + c - 1 }
          return n }
        return x + 0 }
      $1 == "@PG" {
        id = ""; pn = ""; cl = ""
        for (i = 2; i <= NF; i++) { if ($i ~ /^ID:/) id = substr($i, 4); if ($i ~ /^PN:/) pn = substr($i, 4)
                                    if ($i ~ /^CL:/) cl = substr($i, 4) }
        # program = ID, PN and the command words before the first option/path (not file names)
        n = split(cl, w, " "); prog = id " " pn
        for (i = 1; i <= n && i <= 4; i++) { if (w[i] ~ /^-|\//) break; prog = prog " " w[i] }
        opts = " " cl " "; tag = ""
        if (prog ~ /MarkDuplicates|[Mm]arkdup|rmdup|[Dd]edup/) tag = "mark"
        if (prog ~ /rmdup/ || (tag == "mark" && opts ~ /REMOVE_DUPLICATES[= ]*(true|TRUE)| -r | --remove-duplicates /)) tag = "remove"
        t = (prog ~ /view/) ? cl : ""                       # samtools view -F with the 0x400 bit set
        while (match(t, /-F *(0[xX][0-9a-fA-F]+|[0-9]+)/)) {
          v = substr(t, RSTART, RLENGTH); sub(/-F */, "", v)
          if (int(num(v) / 1024) % 2 == 1) tag = "remove"
          t = substr(t, RSTART + RLENGTH) }
        if (tag != "") { gsub(/[ \t]+/, " ", cl); printf "%s[%s]: %s; ", id, tag, substr(cl, 1, 120) }
      }')
  [[ -n $pg ]] || pg="none"

  # flag counts (primary mapped)
  mapped=$(samtools view -@ "$THREADS" -c -F 0x904 "$bam")
  flagged=$(samtools view -@ "$THREADS" -c -F 0x904 -f 0x400 "$bam")
  paired=$( { samtools view -F 0x904 "$bam" 2>/dev/null || true; } | head -1000 | awk '{ if ($2 % 2 == 1) p++ } END { print (p > 0) ? "paired" : "single" }')

  # position-based duplicates, ignoring the 0x400 flag (so it also works if they were only marked)
  if [[ $paired == paired ]]; then
    filt=(-f 0x41 -F 0x904)          # read 1 of each pair
    keyawk='{ s = (int($2 / 16) % 2) ? "-" : "+"; print $3 "\t" $4 "\t" s "\t" $8 "\t" $9 }'
  else
    filt=(-F 0x904)
    # 5' end: reverse-strand reads end at pos + reference length (from CIGAR)
    keyawk='{ s = "+"; p = $4
              if (int($2 / 16) % 2) { s = "-"; c = $6; L = 0
                while (match(c, /[0-9]+[MDN=X]/)) { L += substr(c, RSTART, RLENGTH - 1); c = substr(c, RSTART + RLENGTH) }
                c = $6; while (match(c, /[0-9]+[ISHP]/)) c = substr(c, RSTART + RLENGTH)
                p = $4 + L - 1 }
              print $3 "\t" p "\t" s }'
  fi
  if [[ $MAXREADS -gt 0 ]]; then lim=(head -n "$MAXREADS"); else lim=(cat); fi
  read -r frags uniq < <( { samtools view -@ "$THREADS" "${filt[@]}" "$bam" 2>/dev/null || true; } | "${lim[@]}" | awk -F'\t' "$keyawk" \
      | LC_ALL=C sort -S "$SORTMEM" -T "$TMPD" | uniq -c \
      | awk '{ n += $1; u++ } END { print n + 0, u + 0 }')

  awk -F'\t' -v OFS='\t' -v f="$name" -v r="$real" -v lay="$paired" -v m="$mapped" -v d="$flagged" \
      -v fr="$frags" -v u="$uniq" -v pg="$pg" 'BEGIN {
    fp = (m > 0) ? 100 * d / m : 0
    pp = (fr > 0) ? 100 * (fr - u) / fr : 0
    if (d > 0)                         v = sprintf("MARKED, not removed (%.1f%% flagged)", fp)
    else if (pg ~ /\[remove\]/ || pp < 1) v = sprintf("REMOVED (%.2f%% positional dups left)", pp)
    else if (pg ~ /\[mark\]/)          v = sprintf("marked upstream but flags lost? %.1f%% positional dups", pp)
    else                               v = sprintf("NOT DEDUPLICATED (~%.1f%% duplicates)", pp)
    printf "%s\t%s\t%s\t%d\t%d\t%.2f\t%d\t%.2f\t%s\t%s\n", f, r, lay, m, d, fp, fr, pp, pg, v }' >> "$OUTFILE"
done

echo
cut -f1,3,4,6,8,10 "$OUTFILE" | column -t -s $'\t'
echo
echo "Header (@PG) duplicate steps:"
awk -F'\t' 'NR > 1 { print "  " $1 ": " $9 }' "$OUTFILE"
echo
echo "Full table: $OUTFILE"

# snakePipes keeps its own duplicate reports next to the BAMs it made; list any it finds
echo
echo "Duplicate reports from the upstream pipeline (if any):"
for bam in "${BAMS[@]}"; do dirname "$(dirname "$(readlink -f "$bam")")"; done | sort -u | while read -r d; do
  find "$d" -maxdepth 2 \( -iname '*markdup*' -o -iname '*dedup*' -o -iname '*duplicat*' -o -iname '*.metrics*' \) \
    ! -name '*.bam' ! -name '*.bai' ! -name '*.bw' -type f 2>/dev/null | head -50
done
