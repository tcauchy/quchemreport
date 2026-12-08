"""Full reports compared with their stored snapshots (tests/snapshot.py, tests/snapshots/).

A failure lists the first values, files or lines of the report that changed. If the change is
intended (a [presentation], [science] or [calibration] change approved by the maintainer),
regenerate the snapshot in a separate commit (CONTRIBUTING.md section 1.3).
"""
import pytest

from tests import snapshot


@pytest.mark.slow
@pytest.mark.parametrize("name", sorted(snapshot.CASES))
def test_report_matches_its_snapshot(name, tmp_path):
    status, output = snapshot.run_case(name, str(tmp_path))
    assert status == 0, output[-3000:]
    env_diff, problems = snapshot.compare(name, str(tmp_path), snapshot.ignored_environment_keys())
    if env_diff:
        pytest.skip("other environment than the snapshot's, comparison meaningless: " + "; ".join(env_diff))
    assert not problems, f"{name}: {len(problems)} differences, first ones:\n" + "\n".join(problems[:30])
