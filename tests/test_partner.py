"""Tests for partner() and has_partner()."""

import pandas as pd

from svanno.ops.partner import has_partner, partner


class TestPartner:
    def test_partner_returns_frame(self, gridss_bf):
        pgr = partner(gridss_bf)
        assert len(pgr) == len(gridss_bf)

    def test_partner_is_symmetric(self, gridss_bf):
        pgr = partner(gridss_bf)
        ppgr = partner(pgr)
        # Partner of partner should have same index as original
        assert set(ppgr.df.index) == set(gridss_bf.df.index)

    def test_has_partner_all_true(self, gridss_bf):
        hp = has_partner(gridss_bf)
        assert hp.all(), "All gridss breakends should have partners"

    def test_has_partner_respects_na(self, simple_bf):
        hp = has_partner(simple_bf)
        assert isinstance(hp, pd.Series)
        assert hp.dtype == bool
