import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

import verify_zero_float as vzf


def test_c01_exact_combinatorics_and_coupling():
    res = vzf.cert_c01_exact_combinatorics_and_coupling()
    assert res["status"] == "PASS"
    assert res["checks"] >= 1100


def test_c02_andreief_and_doob_monotonicity_sanity():
    res = vzf.cert_c02_andreief_and_doob_monotonicity_sanity()
    assert res["status"] == "PASS"
    assert res["checks"] >= 100


def test_c03_so5_rigorous_intervals():
    res = vzf.cert_c03_so5_rigorous_intervals()
    assert res["status"] == "PASS"
    assert res["checks"] >= 23


def test_c04_so7_rigorous_intervals():
    res = vzf.cert_c04_so7_rigorous_intervals()
    assert res["status"] == "PASS"
    assert res["checks"] >= 12


def test_c05_all_rank_closed_form_constants():
    res = vzf.cert_c05_all_rank_closed_form_constants()
    assert res["status"] == "PASS"
    assert res["checks"] >= 30


def test_c06_ast_and_lean_axiom_audit():
    res = vzf.cert_c06_ast_and_lean_axiom_audit()
    assert res["status"] == "PASS"
    assert res["ast_audit"] == [0, 0, 0]
    assert res["lean_audited_theorems"] == 32


def test_cli_end_to_end():
    proc = subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "verify_zero_float.py")],
        capture_output=True,
        text=True,
        check=True,
    )
    assert '"overall": "PASS_INTERVAL_AND_EXACT_Q"' in proc.stdout
    assert '"lean_audited_theorems": 32' in proc.stdout
