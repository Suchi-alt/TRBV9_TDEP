#!/usr/bin/env bash
set -euo pipefail

# ╔══════════════════════════════════════════════════════════════════╗
# ║               CONFIGURE YOUR BARCODES HERE                      ║
# ╚══════════════════════════════════════════════════════════════════╝
declare -A BARCODES=(
    [barcode21]="./barcode21"
    [barcode22]="./barcode22"
    [barcode23]="./barcode23"
    [barcode24]="./barcode24"
)

# ── Settings ───────────────────────────────────────────────────────
OUTDIR="./results"
THREADS=8
MIN_QUALITY=8
MIN_LENGTH=100
ENV_NAME="tcr_env"
REF="$HOME/tcr_reference/bcrtcr.fa"
MIN_CLONO_READS=3
# ──────────────────────────────────────────────────────────────────

log()    { echo "[$(date +%H:%M:%S)] $1" >&2; }
log_ok() { echo "[$(date +%H:%M:%S)] OK  $1" >&2; }
log_hdr(){ echo "" >&2; echo "------------------------------------------" >&2; echo "  $1" >&2; echo "------------------------------------------" >&2; }
err()    { echo "[ERROR] $1" >&2; exit 1; }

count_reads() {
    local FQ="$1"
    if [[ "$FQ" == *.gz ]]; then
        echo $(( $(zcat "$FQ" 2>/dev/null | wc -l) / 4 ))
    else
        echo $(( $(wc -l < "$FQ") / 4 ))
    fi
}

# ── 1. Environment ─────────────────────────────────────────────────
setup_environment() {
    log_hdr "ENVIRONMENT CHECK"
    
    # Initialize conda properly
    if [[ -f "$(conda info --base 2>/dev/null)/etc/profile.d/conda.sh" ]]; then
        source "$(conda info --base)/etc/profile.d/conda.sh"
    else
        err "Conda not found. Please install conda/miniconda first."
    fi

    # Check/create environment
    if conda env list | grep -q "^${ENV_NAME} "; then
        log_ok "Conda env '$ENV_NAME' exists"
        conda activate "$ENV_NAME"
    else
        log "Creating conda env '$ENV_NAME' ..."
        conda create -y -n "$ENV_NAME" python=3.10
        conda activate "$ENV_NAME"
        log_ok "Env created"
        
        log "Installing tools (this may take a few minutes) ..."
        # Install each tool individually to catch failures
        conda install -y -c bioconda -c conda-forge \
            trust4 nanofilt seqkit samtools minimap2 pandas matplotlib || {
            err "Failed to install packages. Check your internet connection."
        }
        log_ok "Tools installed"
    fi
    
    # Verify tools - use which/type instead of command -v for conda packages
    local MISSING_TOOLS=()
    
    # Check each tool with multiple possible names
    if ! type nanofilt &>/dev/null && ! type NanoFilt &>/dev/null; then
        MISSING_TOOLS+=("nanofilt/NanoFilt")
    fi
    
    if ! type minimap2 &>/dev/null; then
        MISSING_TOOLS+=("minimap2")
    fi
    
    if ! type samtools &>/dev/null; then
        MISSING_TOOLS+=("samtools")
    fi
    
    if ! python3 -c "import pandas" &>/dev/null; then
        MISSING_TOOLS+=("pandas")
    fi
    
    if ! python3 -c "import matplotlib" &>/dev/null; then
        MISSING_TOOLS+=("matplotlib")
    fi
    
    # TRUST4 can have multiple names
    if ! type RUN_TRUST4 &>/dev/null && ! type run-trust4 &>/dev/null && ! type trust4 &>/dev/null; then
        MISSING_TOOLS+=("TRUST4")
    fi
    
    if [[ ${#MISSING_TOOLS[@]} -gt 0 ]]; then
        log "Missing tools: ${MISSING_TOOLS[*]}"
        log "Attempting to fix installation..."
        
        # Update conda and retry
        conda update -n base -c defaults conda -y
        conda install -y -c bioconda -c conda-forge \
            trust4 nanofilt seqkit samtools minimap2 -c conda-forge
        
        # Install Python packages via pip as fallback
        pip install pandas matplotlib --quiet
        
        # Verify again
        if ! type nanofilt &>/dev/null && ! type NanoFilt &>/dev/null; then
            # Try to find NanoFilt in conda's bin directory
            local CONDA_BIN="$(conda info --base)/envs/$ENV_NAME/bin"
            if [[ -f "$CONDA_BIN/NanoFilt" ]]; then
                export PATH="$CONDA_BIN:$PATH"
                log_ok "Found NanoFilt at $CONDA_BIN/NanoFilt"
            elif [[ -f "$CONDA_BIN/nanofilt" ]]; then
                export PATH="$CONDA_BIN:$PATH"
                log_ok "Found nanofilt at $CONDA_BIN/nanofilt"
            else
                err "NanoFilt not found. Try: pip install nanofilt"
            fi
        fi
    fi
    
    # Set TRUST4 command
    if type RUN_TRUST4 &>/dev/null; then
        export TRUST4_CMD="RUN_TRUST4"
    elif type run-trust4 &>/dev/null; then
        export TRUST4_CMD="run-trust4"
    elif type trust4 &>/dev/null; then
        export TRUST4_CMD="trust4"
    else
        err "TRUST4 not found after installation"
    fi
    log_ok "Using TRUST4 command: $TRUST4_CMD"
    
    # Create alias for NanoFilt (different capitalization)
    if type NanoFilt &>/dev/null && ! type nanofilt &>/dev/null; then
        alias nanofilt='NanoFilt'
        export -f nanofilt 2>/dev/null || true
    fi

    # Download reference if missing
    mkdir -p "$(dirname "$REF")"
    if [[ ! -f "$REF" ]]; then
        log "Downloading IMGT TCR reference ..."
        wget -q --show-progress -O "$REF" \
            https://raw.githubusercontent.com/liulab-dfci/TRUST4/master/human_IMGT+C.fa || {
            # Try alternative source if first fails
            curl -L -o "$REF" \
                https://raw.githubusercontent.com/liulab-dfci/TRUST4/master/human_IMGT+C.fa
        }
        log_ok "Reference downloaded -> $REF"
    else
        log_ok "Reference already present -> $REF"
    fi
}

# ── 2. Merge + filter (FIXED: handles NanoFilt capitalization) ──
merge_and_filter() {
    local DIR="$1" LABEL="$2" WD="$3"
    mkdir -p "$WD"

    local MERGED="$WD/${LABEL}_merged.fastq.gz"
    local FILTERED="$WD/${LABEL}_filtered.fastq"

    # Merge all FASTQ files
    if ls "$DIR"/*.fastq.gz &>/dev/null 2>&1; then
        N=$(ls "$DIR"/*.fastq.gz | wc -l)
        log "  [$LABEL] Merging $N .fastq.gz files ..."
        cat "$DIR"/*.fastq.gz > "$MERGED"
    elif ls "$DIR"/*.fastq &>/dev/null 2>&1; then
        N=$(ls "$DIR"/*.fastq | wc -l)
        log "  [$LABEL] Merging $N .fastq files ..."
        cat "$DIR"/*.fastq | gzip > "$MERGED"
    else
        err "No .fastq or .fastq.gz files found in $DIR"
    fi

    local RAW
    RAW=$(count_reads "$MERGED")
    log "  [$LABEL] Raw reads: $RAW"

    # Filter reads - try both possible command names
    log "  [$LABEL] Filtering (Q>=$MIN_QUALITY, len>=$MIN_LENGTH) ..."
    
    local FILTER_CMD=""
    if type nanofilt &>/dev/null; then
        FILTER_CMD="nanofilt"
    elif type NanoFilt &>/dev/null; then
        FILTER_CMD="NanoFilt"
    else
        err "Neither nanofilt nor NanoFilt found. Try: pip install nanofilt"
    fi
    
    if ! gunzip -c "$MERGED" 2>/dev/null | $FILTER_CMD -q "$MIN_QUALITY" -l "$MIN_LENGTH" > "$FILTERED" 2>/dev/null; then
        # If filtering fails, try without quality filter (just length)
        log "  [$LABEL] Quality filtering failed, trying length-only filter..."
        gunzip -c "$MERGED" 2>/dev/null | $FILTER_CMD -l "$MIN_LENGTH" > "$FILTERED" 2>/dev/null || {
            err "Filtering failed for $LABEL"
        }
    fi

    local PASS PCT
    PASS=$(count_reads "$FILTERED")
    
    if [[ $RAW -eq 0 ]]; then
        PCT="0"
    else
        PCT=$(awk "BEGIN{printf \"%.1f\", $PASS/$RAW*100}")
    fi
    log_ok "  [$LABEL] Kept $PASS / $RAW reads ($PCT%)"

    echo "$FILTERED"
}

# ── 3. Read classification (handles multi-mapping correctly) ──
classify_reads() {
    local FASTQ="$1" LABEL="$2" WD="$3"
    local SAM="$WD/${LABEL}.sam"
    local LOG="$WD/${LABEL}.minimap2.log"

    log "  [$LABEL] Aligning with minimap2 ($THREADS threads) ..."
    minimap2 -ax map-ont -t "$THREADS" "$REF" "$FASTQ" > "$SAM" 2> "$LOG"
    
    if [[ ! -s "$SAM" ]]; then
        err "Alignment failed for $LABEL. Check $LOG"
    fi
    log_ok "  [$LABEL] Alignment done -> $SAM"

    log "  [$LABEL] Classifying reads by TRBV/TRBC gene ..."
    python3 - "$SAM" "$WD" "$LABEL" <<'PYEOF'
import sys, collections

sam, outdir, label = sys.argv[1:]

# Store best classification per read (prioritize TRB genes)
read_class = {}

for line in open(sam):
    if line.startswith('@'): 
        continue
    
    parts = line.split('\t')
    if len(parts) < 11:
        continue
    
    qname = parts[0]
    flag = int(parts[1])
    rname = parts[2]
    
    # Skip secondary (0x100) and supplementary (0x800) alignments
    if flag & 0x100 or flag & 0x800:
        continue
    
    # MAPQ is in field 4
    mapq = int(parts[4]) if len(parts) > 4 else 0
    
    if rname == '*':
        # Unmapped - only assign if we have nothing else
        if qname not in read_class:
            read_class[qname] = ('unmapped', False, mapq)
    else:
        gene = rname.split('*')[0]
        is_trb = gene.startswith('TRB')
        
        # Prioritize TRB genes over others, and higher MAPQ within same category
        if qname not in read_class:
            read_class[qname] = (gene, is_trb, mapq)
        else:
            existing_gene, existing_is_trb, existing_mapq = read_class[qname]
            
            # Replace if this is TRB and existing isn't
            if is_trb and not existing_is_trb:
                read_class[qname] = (gene, is_trb, mapq)
            # Replace if both TRB or both non-TRB, but this has higher MAPQ
            elif is_trb == existing_is_trb and mapq > existing_mapq:
                read_class[qname] = (gene, is_trb, mapq)

# Count classifications
counts = collections.Counter()
trb_reads = 0

for qname, (gene, is_trb, _) in read_class.items():
    if is_trb:
        counts[gene] += 1
        trb_reads += 1
    else:
        if gene == 'unmapped':
            counts['unmapped'] += 1
        else:
            counts['other'] += 1

total = len(read_class)

# Write detailed output
import pandas as pd
df = pd.DataFrame(counts.items(), columns=['gene', 'read_count'])
df = df.sort_values('read_count', ascending=False).reset_index(drop=True)
df.to_csv(f"{outdir}/{label}_read_counts.tsv", sep='\t', index=False)

other = counts.get('other', 0)
unmapped = counts.get('unmapped', 0)

print(f"")
print(f"  READ CLASSIFICATION — {label}")
print(f"  {'-'*40}")
print(f"  Total primary reads : {total}")
print(f"  TRBV/TRBC mapped    : {trb_reads}  ({trb_reads/max(total,1)*100:.1f}%)")
print(f"  Other mapped        : {other}  ({other/max(total,1)*100:.1f}%)")
print(f"  Unmapped            : {unmapped}  ({unmapped/max(total,1)*100:.1f}%)")
print(f"")
print(f"  Top TRBV/TRBC genes:")
trb_df = df[df['gene'].str.startswith('TRB', na=False)]
if len(trb_df) > 0:
    print(trb_df.head(10).to_string(index=False))
else:
    print("  (no TRB genes detected)")
PYEOF
    log_ok "  [$LABEL] Read classification done"
}

# ── 4. TRUST4 ──
run_trust4() {
    local FQ="$1" LABEL="$2" WD="$3"
    local LOG="$WD/${LABEL}.trust4.log"
    
    log "  [$LABEL] Running TRUST4 clonotype assembly ..."
    
    # Run TRUST4
    if ! $TRUST4_CMD -u "$FQ" \
        -f "$REF" \
        --od "$WD" \
        -o "$LABEL" \
        -t "$THREADS" > "$LOG" 2>&1; then
        # Check if it's a "no clonotypes found" case vs real error
        if grep -q "No clonotype" "$LOG" 2>/dev/null || grep -q "No CDR3" "$LOG" 2>/dev/null; then
            log "  [$LABEL] TRUST4: No clonotypes found (normal for very low diversity)"
            # Create empty report file to avoid downstream errors
            touch "$WD/${LABEL}_report.tsv"
        else
            err "TRUST4 failed for $LABEL. Check $LOG"
        fi
    fi

    if [[ -f "$WD/${LABEL}_report.tsv" ]]; then
        local N=0
        if [[ -s "$WD/${LABEL}_report.tsv" ]]; then
            N=$(($(wc -l < "$WD/${LABEL}_report.tsv") - 1))
            N=$((N > 0 ? N : 0))
        fi
        log_ok "  [$LABEL] TRUST4 done — $N clonotype lines"
    else
        log "  [$LABEL] TRUST4 produced no report file (no clonotypes found)"
        touch "$WD/${LABEL}_report.tsv"
    fi
}

# ── 5. Summarise + plot (FIXED argument passing) ──
summarise_combined() {
    local LABEL="$1" WD="$2"
    log "  [$LABEL] Merging read + clonotype counts ..."

    python3 <<PYEOF
import sys, os, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np
from matplotlib.patches import Patch

# Get arguments
wd = "$WD"
label = "$LABEL"
min_clono_reads = $MIN_CLONO_READS

print(f"  Processing {label} with min clono reads = {min_clono_reads}")

# Read read-level counts
read_file = f"{wd}/{label}_read_counts.tsv"
if not os.path.exists(read_file):
    print(f"  Error: {read_file} not found")
    sys.exit(0)

read_df = pd.read_csv(read_file, sep='\t')
read_df = read_df[~read_df['gene'].isin(['unmapped', 'other'])]
if len(read_df) == 0:
    print(f"  No read data for {label}")
    sys.exit(0)
    
read_df.columns = ['gene', 'read_count']

# Read TRUST4 output
trust_df = pd.DataFrame()
report_file = f"{wd}/{label}_report.tsv"

if os.path.exists(report_file) and os.path.getsize(report_file) > 0:
    try:
        with open(report_file) as f:
            first_line = f.readline().strip()
        
        if first_line.startswith('#'):
            trust_df = pd.read_csv(report_file, sep='\s+', comment=None, skiprows=1,
                                   names=['count','freq','cdr3nt','cdr3aa','V','D','J','C','cid','cid_full'])
        else:
            trust_df = pd.read_csv(report_file, sep='\s+', comment=None,
                                   names=['count','freq','cdr3nt','cdr3aa','V','D','J','C','cid','cid_full'])
    except Exception as e:
        print(f"  Warning: Could not parse TRUST4 output: {e}")
        trust_df = pd.DataFrame()

# Process clonotypes
if len(trust_df) > 0 and 'count' in trust_df.columns:
    total_clono = len(trust_df)
    trust_df = trust_df[trust_df['count'] >= min_clono_reads].copy()
    print(f"  Clonotype filter (>={min_clono_reads} reads): kept {len(trust_df)}/{total_clono}")
    
    trust_df['V_gene'] = trust_df['V'].astype(str).str.split('*').str[0].replace('nan', '')
    trust_df['C_gene'] = trust_df['C'].astype(str).str.split('*').str[0].replace('nan', '')
    
    paired = trust_df[
        trust_df['V_gene'].str.startswith('TRBV', na=False) &
        trust_df['C_gene'].str.startswith('TRBC', na=False)
    ]
    
    if len(paired) > 0:
        clono_v = paired.groupby('V_gene')['count'].sum().reset_index()
        clono_v.columns = ['gene', 'clonotype_count']
        clono_c = paired.groupby('C_gene')['count'].sum().reset_index()
        clono_c.columns = ['gene', 'clonotype_count']
        clono = pd.concat([clono_v, clono_c], ignore_index=True)
    else:
        clono = pd.DataFrame(columns=['gene', 'clonotype_count'])
else:
    clono = pd.DataFrame(columns=['gene', 'clonotype_count'])

# Merge
merged = read_df.merge(clono, on='gene', how='outer').fillna(0)
merged['read_count'] = merged['read_count'].astype(int)
merged['clonotype_count'] = merged['clonotype_count'].astype(int)
merged = merged[(merged['read_count'] > 0) | (merged['clonotype_count'] > 0)]

if len(merged) == 0:
    print(f"  No data to plot for {label}")
    sys.exit(0)

# Sort
merged['_sort'] = merged['gene'].str.startswith('TRBC').astype(int)
merged = merged.sort_values(['_sort', 'read_count'], ascending=[False, False]).drop('_sort', axis=1)
output_file = f"{wd}/{label}_final_usage.tsv"
merged.to_csv(output_file, sep='\t', index=False)

# Print table
print(f"")
print(f"  FINAL TABLE — {label}")
print(f"  {'-'*40}")
print(merged.head(20).to_string(index=False))
if len(merged) > 20:
    print(f"  ... {len(merged)} total genes — full table in {label}_final_usage.tsv")

# Plot
n_genes = len(merged)
if n_genes == 0:
    print(f"  No genes to plot for {label}")
    sys.exit(0)
    
fig_w = max(14, min(40, n_genes * 0.55))
fig, ax = plt.subplots(figsize=(fig_w, 7))
x = np.arange(n_genes)
width = 0.38

colors_read = ['#c0392b' if g.startswith('TRBC') else '#2980b9' for g in merged['gene']]
colors_clono = ['#e74c3c' if g.startswith('TRBC') else '#85c1e9' for g in merged['gene']]

ax.bar(x - width/2, merged['read_count'], width, color=colors_read, edgecolor='none', label='Reads')
ax.bar(x + width/2, merged['clonotype_count'], width, color=colors_clono, edgecolor='none', alpha=0.85, label='Clonotypes')

ax.set_xticks(x)
ax.set_xticklabels(merged['gene'], rotation=40, ha='right', fontsize=max(7, min(10, 120 // max(n_genes, 1))))
ax.yaxis.set_major_locator(ticker.MaxNLocator(integer=True))
ax.set_ylabel("Count", fontsize=12, fontweight='bold')
ax.set_title(f"{label} - Read counts vs Paired V+C Clonotypes (≥{min_clono_reads} reads)", fontsize=13, fontweight='bold')
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)

legend_elements = [
    Patch(facecolor='#c0392b', label='TRBC - read level'),
    Patch(facecolor='#e74c3c', label='TRBC - clonotype level'),
    Patch(facecolor='#2980b9', label='TRBV - read level'),
    Patch(facecolor='#85c1e9', label='TRBV - clonotype level'),
]
ax.legend(handles=legend_elements, fontsize=9, frameon=False)

fig.subplots_adjust(bottom=0.28, top=0.92, left=0.07, right=0.97)
plot_file = f"{wd}/{label}_FINAL_plot.png"
plt.savefig(plot_file, dpi=180, bbox_inches='tight')
plt.close()
print(f"  Plot -> {plot_file}")
PYEOF
    log_ok "  [$LABEL] Summarise done"
}

# ── 6. Cross-barcode comparison plot ──
summarise_all() {
    local LABELS=("$@")
    log "Generating cross-barcode comparison plot ..."

    python3 - "$OUTDIR" "${LABELS[@]}" <<'PYEOF'
import sys, os, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np

outdir = sys.argv[1]
labels = sys.argv[2:]

all_dfs = []
for label in labels:
    f = f"{outdir}/{label}/{label}_final_usage.tsv"
    if os.path.exists(f) and os.path.getsize(f) > 0:
        try:
            df = pd.read_csv(f, sep='\t')
            df['barcode'] = label
            all_dfs.append(df)
            print(f"  Loaded {label}: {len(df)} genes")
        except Exception as e:
            print(f"  [WARN] Could not parse {f}: {e}")

if not all_dfs:
    print("No data for cross-barcode plot.")
    sys.exit(0)

combined = pd.concat(all_dfs, ignore_index=True)
pivot = combined.pivot_table(index='gene', columns='barcode', values='read_count', aggfunc='sum').fillna(0)

existing_labels = [l for l in labels if l in pivot.columns]
if not existing_labels:
    print("No matching barcodes found")
    sys.exit(0)

pivot = pivot[existing_labels]
pivot['_is_trbc'] = pivot.index.str.startswith('TRBC').astype(int)
pivot['_total'] = pivot[existing_labels].sum(axis=1)
pivot = pivot.sort_values(['_is_trbc', '_total'], ascending=[False, False])
pivot = pivot.drop(columns=['_is_trbc', '_total'])

n_genes = len(pivot)
n = len(existing_labels)
fig_w = max(16, min(50, n_genes * 0.6 + 2))
fig, ax = plt.subplots(figsize=(fig_w, 7))
x = np.arange(n_genes)
width = 0.75 / n
palette = ['#2980b9', '#27ae60', '#8e44ad', '#e67e22', '#c0392b', '#16a085', '#d35400', '#2c3e50']

for i, label in enumerate(existing_labels):
    vals = pivot[label] if label in pivot.columns else [0] * n_genes
    ax.bar(x + i*width - width*n/2 + width/2, vals, width,
           label=label, color=palette[i % len(palette)], edgecolor='none', alpha=0.85)

ax.set_xticks(x)
ax.set_xticklabels(pivot.index, rotation=40, ha='right', fontsize=max(7, min(10, 120 // max(n_genes, 1))))
ax.yaxis.set_major_locator(ticker.MaxNLocator(integer=True))
ax.set_ylabel("Read count", fontsize=12, fontweight='bold')
ax.set_title("All barcodes - TRBV/TRBC read-level comparison", fontsize=13, fontweight='bold')
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.legend(fontsize=9, frameon=False, loc='upper right')

fig.subplots_adjust(bottom=0.28, top=0.92, left=0.07, right=0.97)
plt.savefig(f"{outdir}/ALL_barcodes_comparison.png", dpi=180, bbox_inches='tight')
plt.close()
print(f"  Saved -> {outdir}/ALL_barcodes_comparison.png")
PYEOF
    log_ok "Cross-barcode plot saved"
}

# ── Main ───────────────────────────────────────────────────────────
main() {
    [[ ${#BARCODES[@]} -eq 0 ]] && err "No barcodes defined. Edit the BARCODES array at the top."

    echo ""
    echo "  ╔════════════════════════════════════════╗"
    echo "  ║        TCR-B PIPELINE v2.0             ║"
    echo "  ╚════════════════════════════════════════╝"
    echo "  Barcodes : ${!BARCODES[*]}"
    echo "  Output   : $OUTDIR"
    echo "  Threads  : $THREADS"
    echo "  Filter   : Q>=$MIN_QUALITY, len>=$MIN_LENGTH"
    echo ""

    for LABEL in "${!BARCODES[@]}"; do
        [[ -d "${BARCODES[$LABEL]}" ]] || err "Directory not found: ${BARCODES[$LABEL]} (for $LABEL)"
    done
    log_ok "All input directories verified"

    mkdir -p "$OUTDIR"
    setup_environment

    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate "$ENV_NAME" || err "Failed to activate $ENV_NAME"

    local ALL_LABELS=()
    local TOTAL=${#BARCODES[@]}
    local IDX=0

    for LABEL in "${!BARCODES[@]}"; do
        IDX=$(( IDX + 1 ))
        local BC_DIR="${BARCODES[$LABEL]}"
        local WD="$OUTDIR/$LABEL"
        ALL_LABELS+=("$LABEL")

        log_hdr "BARCODE $IDX/$TOTAL — $LABEL"

        log "  [$LABEL] Step 1/4 — Merge & filter"
        local FQ
        FQ=$(merge_and_filter "$BC_DIR" "$LABEL" "$WD")

        log "  [$LABEL] Step 2/4 — Read classification"
        classify_reads "$FQ" "$LABEL" "$WD"

        log "  [$LABEL] Step 3/4 — TRUST4"
        run_trust4 "$FQ" "$LABEL" "$WD"

        log "  [$LABEL] Step 4/4 — Summarise & plot"
        summarise_combined "$LABEL" "$WD"

        log_ok "  [$LABEL] All steps complete"
    done

    log_hdr "CROSS-BARCODE COMPARISON"
    summarise_all "${ALL_LABELS[@]}"

    echo ""
    log_ok "ALL DONE — results in $OUTDIR"
    echo ""
}

main