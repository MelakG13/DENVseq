import os
import tempfile
import pandas as pd
import importlib.util

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
SPEC = importlib.util.spec_from_file_location(
    'make_sample_qc', os.path.join(ROOT, 'bin', 'make_sample_qc.py')
)
make_sample_qc = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(make_sample_qc)


def test_parse_nextclade_tsv_extracts_dengue_fields(tmp_path):
    tsv_path = tmp_path / 'sample.nextclade.tsv'
    tsv_path.write_text(
        'seqName\tclade\tsubclade\tgenotype\tqc.overallStatus\taaSubstitutions\tdivergence\tnearestNodeName\n'
        'sample\tDENV-2 clade\tDENV-2.1\tDENV-2\tgood\tE:A123T\t0.42\tDENV2/Ref\n'
    )

    parsed = make_sample_qc.parse_nextclade_tsv(str(tsv_path))

    assert parsed['clade'] == 'DENV-2 clade'
    assert parsed['subclade'] == 'DENV-2.1'
    assert parsed['genotype'] == 'DENV-2'
    assert parsed['nextclade_qc'] == 'good'
    assert parsed['aa_changes'] == 'E:A123T'
    assert parsed['divergence'] == '0.42'
    assert parsed['nearest_reference'] == 'DENV2/Ref'
