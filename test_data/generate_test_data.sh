#!/usr/bin/env bash
# ══════════════════════════════════════════════════════════════════════════════
# generate_test_data.sh — DENVseq
# Convenience wrapper around bin/download_test_data.py
# ══════════════════════════════════════════════════════════════════════════════
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"

GREEN='\033[0;32m'; YELLOW='\033[1;33m'; NC='\033[0m'

echo -e "${GREEN}═══════════════════════════════════════════════════════════${NC}"
echo -e "${GREEN}  DENVseq Test Data Generator${NC}"
echo -e "${GREEN}═══════════════════════════════════════════════════════════${NC}"

# Check dependencies
MISSING=()
for tool in curl python3; do
    command -v "$tool" &>/dev/null || MISSING+=("$tool")
done
if [ ${#MISSING[@]} -gt 0 ]; then
    echo "ERROR: Missing required tools: ${MISSING[*]}"
    exit 1
fi

if ! command -v prefetch &>/dev/null || ! command -v fasterq-dump &>/dev/null; then
    echo -e "${YELLOW}WARNING: sra-tools not found. ENA direct download will be used"
    echo -e "instead where possible. For best reliability, install sra-tools:${NC}"
    echo "  conda install -c bioconda -c conda-forge sra-tools seqtk pigz"
    echo ""
fi

python3 "$SCRIPT_DIR/../bin/download_test_data.py" \
    --outdir "$SCRIPT_DIR" \
    --subsample "${TEST_DATA_SUBSAMPLE:-200000}" \
    "$@"

echo ""
echo -e "${GREEN}Done. To run the pipeline with this test data:${NC}"
echo "  cd $REPO_ROOT"
echo "  nextflow run . -profile docker --platform illumina \\"
echo "      --input test_data/samplesheet_illumina.csv --outdir test_results"
