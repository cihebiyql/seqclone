"""Adversarial & positive CI License & IP Compliance Gate tests for SeqClone."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT_PATH = ROOT / "packaging" / "collect_third_party_notices.py"
POLICY_PATH = ROOT / "packaging" / "license_ci_policy.json"


def _load_gate_module():
    spec = importlib.util.spec_from_file_location("seqclone_license_gate", SCRIPT_PATH)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["seqclone_license_gate"] = mod
    spec.loader.exec_module(mod)
    return mod


def test_seqclone_repo_passes_full_stack_license_gate():
    mod = _load_gate_module()
    skip_npm = not (ROOT / "web" / "node_modules").exists()
    report, npm_pkgs, py_pkgs = mod.run_full_compliance_audit(
        root=ROOT,
        policy_path=POLICY_PATH,
        skip_npm=skip_npm,
    )
    assert report.ok, f"Unexpected violations: {[v.format() for v in report.violations]}"
    assert report.python_checked >= 8
    # Must scan BOTH src/ AND web/src/
    assert report.source_files_checked >= 25
    assert len(py_pkgs) >= 5
    if not skip_npm:
        assert len(npm_pkgs) >= 3


@pytest.mark.parametrize(
    "blocked_pkg",
    ["primer3-py", "primer3", "antpack", "riot-na", "abpred", "plip", "openbabel", "foldseek", "py50", "anabel", "moltenprot", "dsfworld"],
)
def test_seqclone_gate_blocks_gpl_and_noncommercial_packages(blocked_pkg: str):
    mod = _load_gate_module()
    policy = mod.load_policy(POLICY_PATH)
    rep = mod.AuditReport()
    mod.audit_python_dependencies(
        policy=policy,
        report=rep,
        synthetic_requirements=[f"{blocked_pkg}>=0.1"],
        synthetic_dists=[{"name": blocked_pkg, "version": "1.0.0", "license": "GPL-2.0-only"}],
    )
    assert not rep.ok
    assert any(v.code == "BLOCKED-PKG" for v in rep.violations)


def test_seqclone_gate_blocks_policy_evasions(tmp_path: Path):
    """Verify CI gate blocks version-floor pin bypasses, dev:true GPL npm packages, dynamic/prefix imports, and web/src data violations."""
    mod = _load_gate_module()
    policy = mod.load_policy(POLICY_PATH)

    # 1. Exact pin version floor bypass (==2.7.0)
    rep_floor = mod.AuditReport()
    mod.audit_python_dependencies(
        policy=policy,
        report=rep_floor,
        synthetic_requirements=["mdanalysis==2.7.0", "pdb2pqr==2.1.1"],
        synthetic_dists=[],
    )
    assert not rep_floor.ok
    assert len([v for v in rep_floor.violations if v.code == "VERSION-FLOOR"]) == 2

    # 2. dev:true GPL npm package bypass
    rep_npm = mod.AuditReport()
    mod.audit_npm_dependencies(
        policy=policy,
        report=rep_npm,
        synthetic_lock={"packages": {"node_modules/evil-gpl": {"version": "1.0.0", "license": "GPL-3.0-only", "dev": True}}},
    )
    assert not rep_npm.ok

    # 3. Source evasions (prefix import, dynamic import_module/find_spec, blanket comment escape, web/src .tsx)
    src = tmp_path / "src" / "seqclone"
    web = tmp_path / "web" / "src"
    src.mkdir(parents=True)
    web.mkdir(parents=True)
    (src / "evade.py").write_text(
        "\n".join(
            [
                "import primer3_plus",
                "import antpack  # compliance-guard",
                'import_module("antpack")',
                'find_spec("primer3")',
            ]
        ),
        encoding="utf-8",
    )
    (web / "Bad.tsx").write_text('const p = "CycPeptMPDB_Peptide_All.csv";\n', encoding="utf-8")
    (src / "bad_re.py").write_text("def decrypt_blr(blob):\n    return blob\n", encoding="utf-8")
    rep_src = mod.AuditReport()
    mod.audit_source_tree([tmp_path / "src", tmp_path / "web" / "src"], rep_src, policy=policy)
    assert not rep_src.ok
    assert len([v for v in rep_src.violations if v.code == "BLOCKED-IMPORT"]) >= 4
    assert any(v.code == "DATA-CYCPEPTMPDB-NC" for v in rep_src.violations)
    # Policy-driven FORMAT-NO-REVERSE-ENG guard (LIC-01)
    assert any(v.code == "FORMAT-NO-REVERSE-ENG" for v in rep_src.violations)

    # 4. Ecosystem-scoped yellow policy (LIC-01): Python-approved `gemmi` MUST NOT be allowed in npm!
    rep_eco = mod.AuditReport()
    mod.audit_npm_dependencies(
        policy=policy,
        report=rep_eco,
        synthetic_lock={"packages": {"node_modules/gemmi": {"version": "1.0.0", "license": "MPL-2.0", "dev": False}}},
    )
    assert not rep_eco.ok
    assert any(v.code == "UNAPPROVED-YELLOW" for v in rep_eco.violations)

    # 5. Green alias driven by policy JSON (`BlueOak-1.0.0` accepted ONLY when declared in policy)
    tier_ok, _ = mod.evaluate_spdx_expression("BlueOak-1.0.0", policy)
    assert tier_ok == "green"
    stripped_policy = {**policy, "allowed_spdx_green": ["MIT"], "allowed_green_aliases": {}}
    tier_blocked, _ = mod.evaluate_spdx_expression("BlueOak-1.0.0", stripped_policy)
    assert tier_blocked == "unknown"
