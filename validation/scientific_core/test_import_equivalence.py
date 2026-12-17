"""Format-independent import oracle for the controlled scientific fixture."""
from pathlib import Path

import pandas as pd
from pandas.testing import assert_frame_equal

from pichanalysis.core.importer import read_table


HERE = Path(__file__).resolve().parent
COLUMNS = ["Protein IDs", "A_1", "A_2", "B_1", "B_2", "Note"]


def test_csv_tsv_xlsx_equivalence():
    expected = pd.DataFrame([
        ["P1", 10, 12, 20, 22, "ordinary"],
        ["P2;P3", 0, None, 8, 9, "ambiguous group"],
        ["P4", 5, 6, None, 0, "A only"],
    ], columns=COLUMNS)
    for name in ("controlled.csv", "controlled.tsv", "controlled.xlsx"):
        observed, _ = read_table(HERE / "fixtures" / name)
        assert_frame_equal(observed[COLUMNS].reset_index(drop=True), expected,
                           check_dtype=False, check_like=False)
        assert len(observed) == 3
        assert set(observed.columns) == set(COLUMNS)
