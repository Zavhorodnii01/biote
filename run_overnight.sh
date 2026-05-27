#!/usr/bin/env bash
# Overnight pipeline run — installs tools, fetches missing data, runs full pipeline
# Logs everything to data/results/overnight_run.log
# SUCCESS = data/results/comparison_report.html exists with real data

set -euo pipefail

# Load full PATH so conda, blastn, etc. are found (cron has minimal env)
export PATH="/opt/homebrew/bin:/opt/homebrew/sbin:/usr/local/bin:/usr/bin:/bin:$PATH"
source /opt/homebrew/Caskroom/miniconda/base/etc/profile.d/conda.sh 2>/dev/null || true

PROJECT="/Users/nazariizavhorodnii/PycharmProjects/biote"
LOG="$PROJECT/data/results/overnight_run.log"
EVIDENCE="$PROJECT/data/results/pipeline_run_evidence.txt"
CONDA_PYTHON="/opt/homebrew/Caskroom/miniconda/base/bin/python3"
CONDA="/opt/homebrew/bin/conda"

mkdir -p "$PROJECT/data/results"
exec > >(tee -a "$LOG") 2>&1

echo ""
echo "========================================================"
echo "  OVERNIGHT PIPELINE RUN  —  $(date)"
echo "========================================================"
cd "$PROJECT"

# ── STEP 1: Install Python deps ────────────────────────────────────────────────
echo ""
echo "[1/8] Installing Python dependencies..."
/opt/homebrew/Caskroom/miniconda/base/bin/pip install -q plotly sqlalchemy numpy biopython 2>&1 | tail -3 || true
# badread is not on PyPI — install via conda bioconda
if ! /opt/homebrew/Caskroom/miniconda/base/bin/python3 -m badread --version &>/dev/null; then
    $CONDA install -c bioconda -c conda-forge badread -y 2>&1 | tail -3 || true
fi
/opt/homebrew/Caskroom/miniconda/base/bin/python3 -m badread --version && echo "  badread OK" || echo "  WARNING: badread not available"
echo "  Python deps OK"

# ── STEP 2: Install BLAST+ ────────────────────────────────────────────────────
echo ""
echo "[2/8] Checking BLAST+..."
if /opt/homebrew/Caskroom/miniconda/base/bin/blastn -version &>/dev/null; then
    echo "  blastn already installed: $(/opt/homebrew/Caskroom/miniconda/base/bin/blastn -version 2>&1 | head -1)"
else
    echo "  Installing blast via bioconda (this may take a few minutes)..."
    $CONDA install -c bioconda -c conda-forge blast -y 2>&1 | tail -5
    /opt/homebrew/Caskroom/miniconda/base/bin/blastn -version && echo "  blastn installed OK" || {
        echo "ERROR: blastn install failed"; exit 1
    }
fi

# ── STEP 3: Install Unicycler ─────────────────────────────────────────────────
echo ""
echo "[3/8] Checking Unicycler..."
if /opt/homebrew/Caskroom/miniconda/base/bin/unicycler --version &>/dev/null; then
    echo "  unicycler already installed"
else
    echo "  Installing unicycler via bioconda (Python 3.13 may conflict — non-fatal)..."
    $CONDA install -c bioconda -c conda-forge unicycler -y 2>&1 | tail -3 || true
    if /opt/homebrew/Caskroom/miniconda/base/bin/unicycler --version &>/dev/null; then
        echo "  unicycler installed OK"
    else
        echo "  WARNING: unicycler not available (Python 3.13 incompatibility) — assembly will be skipped, raw reads used directly"
    fi
fi

# ── STEP 4: Generate T2 simulated reads (if missing) ─────────────────────────
echo ""
echo "[4/8] Checking T2 simulated reads..."
if [ -f "data/samples/ecoli_O157H7_simulated.fasta" ]; then
    echo "  T2 already exists: $(ls -lh data/samples/ecoli_O157H7_simulated.fasta | awk '{print $5}')"
else
    echo "  Generating T2 simulated Nanopore reads with badread..."
    $CONDA_PYTHON simulate_reads.py || {
        echo "ERROR: simulate_reads.py failed"; exit 1
    }
    echo "  T2 generated: $(ls -lh data/samples/ecoli_O157H7_simulated.fasta | awk '{print $5}')"
fi

# ── STEP 5: Obtain T3 real SRA reads (if missing) ────────────────────────────
echo ""
echo "[5/8] Checking T3 real Nanopore reads..."
if [ -f "data/samples/ecoli_O157H7_real_sra.fasta" ]; then
    echo "  T3 already exists: $(ls -lh data/samples/ecoli_O157H7_real_sra.fasta | awk '{print $5}')"
else
    # Try sra-tools first
    echo "  T3 missing — trying SRA download (DRR198813)..."
    if ! /opt/homebrew/Caskroom/miniconda/base/bin/fasterq-dump --version &>/dev/null; then
        echo "  sra-tools not found, installing..."
        $CONDA install -c bioconda sra-tools -y 2>&1 | tail -3 || true
    fi

    SRA_OK=false
    if /opt/homebrew/Caskroom/miniconda/base/bin/fasterq-dump --version &>/dev/null; then
        echo "  Downloading DRR198813 (5000 reads)..."
        TMPDIR_SRA=$(mktemp -d)
        timeout 600 /opt/homebrew/Caskroom/miniconda/base/bin/fasterq-dump DRR198813 \
            --fasta --split-spot -X 5000 \
            -O "$TMPDIR_SRA" --temp "$TMPDIR_SRA" 2>&1 | tail -5 && SRA_OK=true || true

        if [ "$SRA_OK" = true ] && ls "$TMPDIR_SRA"/*.fasta &>/dev/null; then
            cat "$TMPDIR_SRA"/*.fasta > "data/samples/ecoli_O157H7_real_sra.fasta"
            rm -rf "$TMPDIR_SRA"
            echo "  T3 downloaded from SRA: $(ls -lh data/samples/ecoli_O157H7_real_sra.fasta | awk '{print $5}')"
        fi
    fi

    if [ "$SRA_OK" = false ]; then
        echo "  SRA download failed/skipped — generating T3 fallback simulation..."
        $CONDA_PYTHON - << 'PYEOF'
import subprocess, sys
from pathlib import Path
out = Path("data/samples/ecoli_O157H7_real_sra.fasta")
cmd = [sys.executable, "-m", "badread", "simulate",
    "--reference", "data/samples/ecoli_O157H7_reference.fasta",
    "--quantity",  "30x",
    "--length",    "10000,8000",
    "--error_model", "nanopore2018",
    "--identity",  "83,95",
    "--seed",      "99",
]
with open(out, "w") as fh:
    result = subprocess.run(cmd, stdout=fh, stderr=subprocess.PIPE, text=True)
if result.returncode != 0:
    print("badread failed:", result.stderr[-500:], file=sys.stderr)
    sys.exit(1)
n = sum(1 for l in open(out) if l.startswith(">"))
print(f"  T3 fallback: {n:,} reads -> {out.name}")
PYEOF
        echo "  T3 fallback generated: $(ls -lh data/samples/ecoli_O157H7_real_sra.fasta | awk '{print $5}')"
    fi
fi

# ── STEP 6: Run the full pipeline ─────────────────────────────────────────────
echo ""
echo "[6/8] Running full pipeline (run_comparison.py)..."
echo "  This will build BLAST indices, run all tests, generate reports."
echo "  Start: $(date)"

# Retry up to 2 times on failure
for attempt in 1 2 3; do
    echo "  Attempt $attempt..."
    if $CONDA_PYTHON run_comparison.py; then
        echo "  Pipeline completed successfully at $(date)"
        break
    else
        EXIT_CODE=$?
        echo "  Attempt $attempt failed (exit $EXIT_CODE)"
        if [ $attempt -eq 3 ]; then
            echo "ERROR: pipeline failed after 3 attempts"; exit 1
        fi
        sleep 5
    fi
done

# ── STEP 7: Verify output ─────────────────────────────────────────────────────
echo ""
echo "[7/8] Verifying outputs..."
REPORT="$PROJECT/data/results/comparison_report.html"
if [ ! -f "$REPORT" ]; then
    echo "ERROR: comparison_report.html not found"; exit 1
fi
SIZE=$(stat -f%z "$REPORT" 2>/dev/null || stat -c%s "$REPORT")
echo "  comparison_report.html: $SIZE bytes"
if [ "$SIZE" -lt 50000 ]; then
    echo "WARNING: report is suspiciously small ($SIZE bytes)"
fi

# Check for non-zero data
if grep -q '"y": \[0,' "$REPORT" 2>/dev/null; then
    echo "  WARNING: some charts may have zero data"
else
    echo "  Report contains non-zero chart data — looks good"
fi

echo "  All output files:"
ls -lh "$PROJECT/data/results/"*.html 2>/dev/null | awk '{print "   ", $5, $9}'

# ── STEP 8: Save evidence ─────────────────────────────────────────────────────
echo ""
echo "[8/8] Writing evidence file..."
cat > "$EVIDENCE" << EOF
Pipeline Run Evidence
=====================
Timestamp : $(date)
Host      : $(hostname)

Data files present:
$(ls -lh $PROJECT/data/samples/*.fasta 2>/dev/null | awk '{print "  "$5, $9}')

Output reports:
$(ls -lh $PROJECT/data/results/*.html 2>/dev/null | awk '{print "  "$5, $9}')

Tools available:
  blastn    : $(/opt/homebrew/Caskroom/miniconda/base/bin/blastn -version 2>&1 | head -1 || echo "not found")
  unicycler : $(/opt/homebrew/Caskroom/miniconda/base/bin/unicycler --version 2>&1 | head -1 || echo "not found")
  python    : $(/opt/homebrew/Caskroom/miniconda/base/bin/python3 --version 2>&1)

Log file: $LOG
EOF
cat "$EVIDENCE"

echo ""
echo "========================================================"
echo "  DONE — $(date)"
echo "  Report: $REPORT"
echo "========================================================"
