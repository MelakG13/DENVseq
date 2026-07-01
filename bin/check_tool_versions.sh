#!/usr/bin/env bash
# ══════════════════════════════════════════════════════════════════════════════
# check_tool_versions.sh — DENV-WGS Version Audit
# Verifies installed tool versions match pipeline requirements.
# Run after installation: bash scripts/check_tool_versions.sh
# ══════════════════════════════════════════════════════════════════════════════

GREEN='\033[0;32m'; YELLOW='\033[1;33m'; RED='\033[0;31m'
BOLD='\033[1m'; NC='\033[0m'

pass() { echo -e "${GREEN}  ✓ PASS${NC}  $1"; }
warn() { echo -e "${YELLOW}  ⚠ WARN${NC}  $1"; }
fail() { echo -e "${RED}  ✗ FAIL${NC}  $1"; }

echo -e "${BOLD}"
echo "╔══════════════════════════════════════════════════════════════╗"
echo "║  DENV-WGS Tool Version Audit — $(date '+%Y-%m-%d')            "
echo "╚══════════════════════════════════════════════════════════════╝"
echo -e "${NC}"

ERRORS=0; WARNS=0

check_version() {
    local tool="$1"
    local required="$2"
    local cmd="$3"
    local env="$4"

    # Try direct, then via conda run
    local actual=""
    if command -v "$tool" &>/dev/null; then
        actual=$(eval "$cmd" 2>/dev/null | head -1 | grep -oP '[\d]+\.[\d]+[\.\d]*' | head -1)
    elif [ -n "$env" ]; then
        actual=$(conda run -n "$env" bash -c "$cmd" 2>/dev/null | head -1 | grep -oP '[\d]+\.[\d]+[\.\d]*' | head -1)
    fi

    if [ -z "$actual" ]; then
        fail "$tool: not found (required $required, env: $env)"
        ERRORS=$((ERRORS+1))
    elif [ "$actual" = "$required" ]; then
        pass "$tool: $actual"
    else
        # Compare major.minor
        req_major=$(echo "$required" | cut -d. -f1)
        req_minor=$(echo "$required" | cut -d. -f2)
        act_major=$(echo "$actual"   | cut -d. -f1)
        act_minor=$(echo "$actual"   | cut -d. -f2)
        if [ "$act_major" -lt "$req_major" ] 2>/dev/null || \
           { [ "$act_major" = "$req_major" ] && [ "$act_minor" -lt "$req_minor" ] 2>/dev/null; }; then
            fail "$tool: found $actual, required >=$required (env: $env)"
            ERRORS=$((ERRORS+1))
        else
            warn "$tool: found $actual (required $required) — newer version, should be OK"
            WARNS=$((WARNS+1))
        fi
    fi
}

echo "── Quality Control ─────────────────────────────────────────────"
check_version "fastqc"   "0.12.1" "fastqc --version"   "denv_qc"
check_version "fastp"    "0.23.4" "fastp --version"     "denv_qc"
check_version "multiqc"  "1.27"   "multiqc --version"   "denv_qc"

echo ""
echo "── Host Depletion ──────────────────────────────────────────────"
check_version "hostile"  "2.0.2"  "hostile --version"   "denv_hostile"
check_version "bowtie2"  "2.5.4"  "bowtie2 --version"   "denv_hostile"

# Hostile v2-specific: verify correct API
echo -n "  Checking Hostile v2 API (index fetch)... "
if conda run -n denv_hostile hostile index list &>/dev/null 2>&1; then
    echo -e "${GREEN}OK${NC}"
else
    echo -e "${YELLOW}WARNING: hostile index list failed (may need internet for first run)${NC}"
    WARNS=$((WARNS+1))
fi

# Check viral-masked index is available or can be fetched
echo -n "  Checking viral-masked index availability... "
INDEX_NAME="human-t2t-hla.rs-viral-202401_ml-phage-202401"
if conda run -n denv_hostile hostile index list 2>/dev/null | grep -q "$INDEX_NAME"; then
    echo -e "${GREEN}OK — $INDEX_NAME cached${NC}"
elif [ -d "databases/hostile/$INDEX_NAME" ]; then
    echo -e "${GREEN}OK — found in databases/hostile/${NC}"
else
    echo -e "${YELLOW}Not cached — will download on first run${NC}"
    WARNS=$((WARNS+1))
fi

echo ""
echo "── Taxonomic Classification ─────────────────────────────────────"
check_version "kraken2"  "2.1.3"  "kraken2 --version"   "denv_taxonomy"
check_version "bracken"  "2.9"    "bracken"             "denv_taxonomy"
check_version "ktImportText" "2.8" "ktImportText 2>&1 | head -1" "denv_taxonomy"

echo ""
echo "── Reference Mapping ────────────────────────────────────────────"
check_version "bwa-mem2" "2.2.1"  "bwa-mem2 version"    "denv_mapping"
check_version "samtools" "1.21"   "samtools --version"   "denv_mapping"
check_version "picard"   "3.3.0"  "picard MarkDuplicates --version 2>&1" "denv_mapping"
check_version "mosdepth" "0.3.9"  "mosdepth --version"  "denv_mapping"

echo ""
echo "── Variant Calling ──────────────────────────────────────────────"
check_version "ivar"     "1.4.3"  "ivar version"        "denv_variants"
check_version "bcftools" "1.21"   "bcftools --version"  "denv_variants"

echo ""
echo "── Serotyping / BLAST ───────────────────────────────────────────"
check_version "mash"     "2.3"    "mash --version"      "denv_mapping"
check_version "blastn"   "2.16.0" "blastn -version"     "denv_mapping"
check_version "spades.py" "4.0.0" "spades.py --version" "denv_mapping"

echo ""
echo "── Clade Assignment ─────────────────────────────────────────────"
check_version "nextclade" "3.14.0" "nextclade --version" "denv_nextclade"

# Nextclade v3.14.0-specific: verify DENV dataset names
echo -n "  Checking Nextclade DENV dataset availability... "
for ST in denv1 denv2 denv3 denv4; do
    DSET="nextstrain/dengue/${ST}"
    if conda run -n denv_nextclade nextclade dataset list 2>/dev/null | grep -q "$DSET"; then
        echo -n "${GREEN}${ST}✓${NC} "
    else
        echo -n "${YELLOW}${ST}?${NC} "
    fi
done
echo ""

echo ""
echo "── Alignment & Phylogeny ────────────────────────────────────────"
check_version "mafft"    "7.526"  "mafft --version"     "denv_phylogeny"
check_version "iqtree2"  "2.3.6"  "iqtree2 --version"   "denv_phylogeny"

echo ""
echo "── Python packages ──────────────────────────────────────────────"
for pkg in biopython pandas numpy matplotlib xlsxwriter; do
    ver=$(python3 -c "import $pkg; print($pkg.__version__)" 2>/dev/null || \
          conda run -n denv_reporting python3 -c "import $pkg; print($pkg.__version__)" 2>/dev/null || echo "NOT FOUND")
    if [ "$ver" = "NOT FOUND" ]; then
        fail "python: $pkg not found"
        ERRORS=$((ERRORS+1))
    else
        pass "python: $pkg $ver"
    fi
done

echo ""
echo "── Workflow engine ──────────────────────────────────────────────"
check_version "snakemake" "8.0"   "snakemake --version" ""

echo ""
echo "══════════════════════════════════════════════════════════════════"
if [ $ERRORS -eq 0 ] && [ $WARNS -eq 0 ]; then
    echo -e "${GREEN}${BOLD}All checks passed! Pipeline is ready to run.${NC}"
elif [ $ERRORS -eq 0 ]; then
    echo -e "${YELLOW}${BOLD}$WARNS warning(s). Pipeline should work but review above.${NC}"
else
    echo -e "${RED}${BOLD}$ERRORS error(s), $WARNS warning(s). Fix errors before running.${NC}"
fi
echo "══════════════════════════════════════════════════════════════════"
exit $ERRORS
