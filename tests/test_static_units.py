#!/usr/bin/env python3
# -*- coding: utf-8 -*-

'''
QSDsan: Quantitative Sustainable Design for sanitation and resource recovery systems

This module is developed by:

    mrsoarer-rgb <346015253+mrsoarer-rgb@users.noreply.github.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/QSDsan/blob/main/LICENSE.txt
for license details.
'''

import pytest
from numpy.testing import assert_allclose

__all__ = (
    'test_wwtpump_building_cost_and_unit_cost',
    'test_wwtpump_design_methods_respect_zero_and_none_q_mgd',
    'test_sludge_pump_cost_without_design',
    'test_wwtpump_decorator_creates_per_instance_pumps_and_handles_system_flowsheet',
    'test_belt_thickener_power_consumption',
    'test_sludge_thickening_denom_nonpositive_skips',
    'test_sludge_thickening_mc_at_split_empty_sludge',
    'test_sludge_centrifuge_sizing_zero_and_large_remainder',
    'test_sludge_separator_clamps_excess_water',
    'test_sludge_pasteurization_dry_sludge_no_evaporation',
    'test_sludge_pasteurization_lpg_mode_empties_biogas_and_air',
    'test_drying_bed_empty_feed_resets_outputs',
    'test_sludge_digester_applies_kwargs',
    )


def _setup_wwt():
    import qsdsan as qs
    qs.main_flowsheet.clear()
    cmps = qs.utils.create_example_wwt_components()
    qs.set_thermo(cmps)
    return qs, cmps


def _setup_sanitation():
    import qsdsan as qs
    qs.main_flowsheet.clear()
    cmps = qs.utils.create_example_sanitation_components()
    qs.set_thermo(cmps)
    return qs, cmps


def test_wwtpump_building_cost_and_unit_cost():
    qs, _ = _setup_wwt()
    from qsdsan.unit_operations import WWTpump

    ws = qs.WasteStream('ws_pump_bld', H2O=100, units='m3/hr')
    p_no_bld = WWTpump('P_no_bld', ins=ws, pump_type='lift',
                       add_inputs=(1, 10), include_building_cost=False)
    assert p_no_bld.building_unit_cost == 0.

    p_zero = WWTpump('P_zero', ins=ws.copy(), pump_type='lift', Q_mgd=0.,
                     add_inputs=(1, 10), include_building_cost=True)
    assert p_zero.building_unit_cost == 90
    p_zero._design()
    p_zero._cost()
    assert p_zero.baseline_purchase_costs['Pump building'] == 0.

    # Q_mgd=150 -> GPM = 104,166.67 (> 80,000), split into N=2 buildings.
    p_big = WWTpump('P_big', ins=ws.copy(), pump_type='lift', Q_mgd=150.,
                    add_inputs=(2, 10), include_building_cost=True)
    p_big._design()
    p_big._cost()
    gpm = 150. * 1e6 / 24 / 60
    gpm_i = gpm / 2
    expected_area = 2 * (0.0284 * gpm_i + 640)
    assert_allclose(
        p_big.baseline_purchase_costs['Pump building'],
        expected_area * p_big.building_unit_cost,
        )


def test_wwtpump_design_methods_respect_zero_and_none_q_mgd():
    qs, _ = _setup_wwt()
    from qsdsan.unit_operations import WWTpump

    # Use a large feed flow so default Q_mgd produces a larger pipe than Q_mgd=0.
    ws = qs.WasteStream('ws_pump_q', H2O=2000, units='m3/hr')
    cases = [
        ('permeate_cross-flow', 'design_permeate_cross_flow', (2, 10., 5., False)),
        ('retentate_CSTR', 'design_retentate_CSTR', (2,)),
        ('retentate_AF', 'design_retentate_AF', (2, 10.)),
        ('recirculation_CSTR', 'design_recirculation_CSTR', (30.,)),
        ('recirculation_AF', 'design_recirculation_AF', (2, 10., 10.)),
        ('lift', 'design_lift', (2, 10.)),
        ('chemical', 'design_chemical', ()),
    ]
    for idx, (pump_type, method_name, add_inputs) in enumerate(cases):
        pump = WWTpump(
            f'P_case_{idx}', ins=ws.copy(),
            pump_type=pump_type, add_inputs=add_inputs,
        )
        orig_q = pump.Q_mgd
        assert orig_q > 10.
        method = getattr(pump, method_name)

        pipe_none, pump_none, hdpe_none = method(Q_mgd=None)
        pipe_zero, pump_zero, hdpe_zero = method(Q_mgd=0.)

        assert_allclose(pump.Q_mgd, orig_q)
        assert pipe_zero < pipe_none
        assert pump_zero == pump_none
        if pump_type == 'chemical':
            assert hdpe_none > 0.
            assert hdpe_zero == 0.


def test_sludge_pump_cost_without_design():
    qs, _ = _setup_wwt()
    from qsdsan.unit_operations import SludgePump

    ws = qs.WasteStream('ws_sp_nodesign', H2O=10, units='m3/hr')
    sp = SludgePump('SP_nodesign', ins=ws)
    sp.baseline_purchase_costs['Pump'] = 123.
    sp.power_utility.rate = 5.
    sp._cost()
    assert sp.baseline_purchase_costs == {}
    assert sp.power_utility.rate == 0.


def test_wwtpump_decorator_creates_per_instance_pumps_and_handles_system_flowsheet():
    qs, _ = _setup_wwt()
    from qsdsan.unit_operations import wwtpump

    @wwtpump('feed', pump_type='lift', add_inputs=(1, 10), include_OM_cost=True)
    @wwtpump('eff', ins=lambda u: u.outs[0], pump_type='lift', add_inputs=(1, 10))
    class _UnitWithPump(qs.SanUnit):
        _N_ins = 1
        _N_outs = 1

        def _run(self):
            self.outs[0].copy_like(self.ins[0])

    # Instant connection and delayed connection with different flows.
    ws1 = qs.WasteStream('u1_in', H2O=100, units='m3/hr')
    u1 = _UnitWithPump('U1', ins=ws1)
    u2 = _UnitWithPump('U2')
    ws2 = qs.WasteStream('u2_in', H2O=200, units='m3/hr')
    ws2 - u2

    assert u1.feed_pump is not u2.feed_pump
    assert u1.feed_pump.ID == 'U1_feed'
    assert u2.feed_pump.ID == 'U2_feed'
    assert u1.feed_pump in u1.auxiliary_units
    assert u1.eff_pump in u1.auxiliary_units
    assert u1.feed_pump.ID not in {u.ID for u in qs.main_flowsheet.unit}

    u1.simulate()
    u2.simulate()
    assert_allclose(
        u1.baseline_purchase_costs['Feed pump - Pump'],
        u1.feed_pump.baseline_purchase_costs['Pump'],
    )
    assert_allclose(
        u1.baseline_purchase_costs['Eff pump - Pump'],
        u1.eff_pump.baseline_purchase_costs['Pump'],
    )
    assert_allclose(
        u1.installed_costs['Feed pump - Pump'],
        u1.feed_pump.installed_costs['Pump'],
    )
    assert_allclose(
        u1.power_utility.consumption,
        u1.feed_pump.power_utility.consumption + u1.eff_pump.power_utility.consumption,
    )
    assert u1.add_OPEX['Feed pump - Pump operating'] > 0.
    assert u1.add_OPEX['Feed pump - Pump maintenance'] > 0.
    assert u2.baseline_purchase_costs['Feed pump - Pump'] > u1.baseline_purchase_costs['Feed pump - Pump']
    assert u2.power_utility.consumption > u1.power_utility.consumption
    assert u1.ins[0] is ws1
    assert ws1.source is None

    # Exercise int, 1-tuple, stream-ID str, invalid multi-stream tuple, and custom _cost.
    @wwtpump('by_idx', ins=0, pump_type='lift', add_inputs=(1, 10))
    @wwtpump('by_tuple', ins=(ws1,), pump_type='lift', add_inputs=(1, 10))
    @wwtpump('by_id', ins='u1_in', pump_type='lift', add_inputs=(1, 10))
    class _UnitWithCost(qs.SanUnit):
        _N_ins = 1
        _N_outs = 1

        def _run(self):
            self.outs[0].copy_like(self.ins[0])

        def _cost(self):
            self.baseline_purchase_costs['Tank'] = 1000.

    u_cost = _UnitWithCost('U_cost', ins=ws1.copy('uc_in'))
    u_cost.simulate()
    assert u_cost.baseline_purchase_costs['Tank'] == 1000.
    assert 'By idx pump - Pump' in u_cost.baseline_purchase_costs
    assert 'By tuple pump - Pump' in u_cost.baseline_purchase_costs
    assert 'By id pump - Pump' in u_cost.baseline_purchase_costs

    @wwtpump('bad', ins=(ws1, ws2), pump_type='lift', add_inputs=(1, 10))
    class _UnitBadIns(qs.SanUnit):
        _N_ins = 1
        _N_outs = 1

    with pytest.raises(ValueError, match='single inlet stream'):
        _UnitBadIns('U_bad', ins=ws1.copy('ub_in'))

    # Also exercise the flowsheet-switching branch when self.system is set.
    orig_fs = qs.main_flowsheet.ID
    other_fs = qs.Flowsheet('other_wwtpump_fs')

    class _DummySystem:
        flowsheet = other_fs

    @wwtpump('aux', pump_type='sludge', Q_mgd=0.2)
    class _UnitWithSystem(qs.SanUnit):
        _N_ins = 1
        _N_outs = 1

        @property
        def system(self):
            return _DummySystem()

    try:
        u_sys = _UnitWithSystem('', ins=qs.WasteStream('usys_in', H2O=5, units='m3/hr'))
        assert u_sys.aux_pump.ID == f'{u_sys.ID}_aux'
        assert qs.main_flowsheet.ID == other_fs.ID
    finally:
        qs.main_flowsheet.set_flowsheet(orig_fs)


def test_belt_thickener_power_consumption():
    qs, _ = _setup_wwt()
    from qsdsan.unit_operations import BeltThickener

    ws_empty = qs.WasteStream('ws_bt_empty')
    bt_skip = BeltThickener('BT_skip', ins=ws_empty, outs=('eff_s', 'sl_s'), solids=('X', 'X_inert'))
    bt_skip._run()
    bt_skip._design()
    bt_skip._cost()
    assert bt_skip.SKIPPED is True
    assert bt_skip.power_utility.consumption == 0.

    ws = qs.WasteStream('ws_bt', H2O=150, X=0.75, X_inert=0.3, units='m3/hr')
    bt = BeltThickener('BT_run', ins=ws, outs=('eff_r', 'sl_r'), solids=('X', 'X_inert'))
    bt.simulate()
    assert bt.SKIPPED is False
    expected_total = (
        bt.power_demand * bt.N_thickener
        + bt.effluent_pump.power_utility.consumption
        + bt.sludge_pump.power_utility.consumption
    )
    assert_allclose(bt.power_utility.consumption, expected_total)


def test_sludge_thickening_denom_nonpositive_skips():
    qs, _ = _setup_wwt()
    from qsdsan.unit_operations import SludgeThickening

    # No solids and mixed moisture == target moisture (0.5) => denom == 0.
    ws = qs.WasteStream('ws_thk_denom', H2O=50, Substrate=50, units='kg/hr')
    thk = SludgeThickening(
        'THK_denom', ins=ws, outs=('eff', 'sludge'),
        sludge_moisture=0.5, solids=('X', 'X_inert'),
    )
    thk.run()
    assert thk.SKIPPED is True
    assert thk.outs[0].F_mass == 0.
    assert_allclose(thk.outs[1].F_mass, 100.)


def test_sludge_thickening_mc_at_split_empty_sludge():
    qs, _ = _setup_wwt()
    from qsdsan.unit_operations import SludgeThickening

    ws = qs.WasteStream('ws_thk_mc', H2O=100, units='kg/hr')
    thk = SludgeThickening(
        'THK_mc', ins=ws, outs=('eff', 'sludge'),
        sludge_moisture=0.96, solids=('X', 'X_inert'),
    )
    thk._mixed.mix_from(thk.ins)
    eff, sludge = thk.outs
    eff.empty()
    sludge.empty()
    val = SludgeThickening._mc_at_split(1.0, thk.solubles, thk._mixed, eff, sludge, 0.96)
    assert val == -0.96


def test_sludge_centrifuge_sizing_zero_and_large_remainder():
    qs, _ = _setup_wwt()
    from qsdsan.unit_operations import SludgeCentrifuge

    m3_per_hr_per_gpm = 60.0 / qs.utils.auom('m3').conversion_factor('gallon')

    def _run_centrifuge(flow_gpm, tag):
        ws = qs.WasteStream(f'ws_cent_{tag}')
        if flow_gpm > 0:
            ws.imass['H2O'] = flow_gpm * m3_per_hr_per_gpm * 1000.
            ws.F_vol = flow_gpm * m3_per_hr_per_gpm
        cent = SludgeCentrifuge(
            f'CENT_{tag}', ins=ws, outs=(f'eff_{tag}', f'cake_{tag}'),
            solids=('X', 'X_inert'), include_construction=False,
        )
        cent._run()
        cent._design()
        return cent.design_results

    d0 = _run_centrifuge(0., 'zero')
    assert d0['Number of large centrifuge'] == 0
    assert d0['Number of small centrifuge'] == 0
    assert d0['Centrifuge stainless steel'] == 0.

    # Remainder 100 gpm (> 80) adds a large centrifuge.
    d100 = _run_centrifuge(100., '100')
    assert d100['Number of large centrifuge'] == 1
    assert d100['Number of small centrifuge'] == 0

    # 260 = 1*170 + 90 (rem > 80) -> 2 large, 0 small.
    d260 = _run_centrifuge(260., '260')
    assert d260['Number of large centrifuge'] == 2
    assert d260['Number of small centrifuge'] == 0

    # 200 = 1*170 + 30 (0 < rem <= 80) -> 1 large, 1 small.
    d200 = _run_centrifuge(200., '200')
    assert d200['Number of large centrifuge'] == 1
    assert d200['Number of small centrifuge'] == 1

    # Exact multiple 170 -> 1 large, 0 small.
    d170 = _run_centrifuge(170., '170')
    assert d170['Number of large centrifuge'] == 1
    assert d170['Number of small centrifuge'] == 0


def test_sludge_separator_clamps_excess_water():
    qs, _ = _setup_sanitation()
    from qsdsan.unit_operations import SludgeSeparator

    # Required water in settled solids: 0.9*(100+10) - 10 = 89 kg/hr > 10 kg/hr influent water.
    ws = qs.WasteStream('ws_sep', H2O=10, OtherSS=100, units='kg/hr')
    sep = SludgeSeparator('SEP_clamp', ins=ws, outs=('liq', 'sol'),
                          split=0.1, settled_frac=0.9)
    with pytest.warns(UserWarning, match='exceeds influent water'):
        sep.run()
    assert_allclose(sep.outs[1].imass['H2O'], 10.)
    assert_allclose(sep.outs[0].imass['H2O'], 0.)


def test_sludge_pasteurization_dry_sludge_no_evaporation():
    qs, _ = _setup_sanitation()
    from qsdsan.unit_operations import SludgePasteurization

    # target_MC=0.1 with 100 kg/hr dry matter requires 11.11 kg/hr water (> 5 kg/hr feed).
    sludge = qs.WasteStream('sludge_dry', H2O=5, OtherSS=100, units='kg/hr')
    biogas = qs.WasteStream('biogas_dry', CH4=10, units='kg/hr')
    sp = SludgePasteurization(
        'SP_dry', ins=(biogas, 'air_dry', sludge, 'lpg_dry'),
        outs=('used_dry', 'lost_dry', 'wasted_dry', 'treated_dry'),
        if_combustion=False, if_biogas=True, target_MC=0.1,
    )
    sp.run()
    assert_allclose(sp.outs[3].imass['H2O'], 5.)


def test_sludge_pasteurization_lpg_mode_empties_biogas_and_air():
    qs, _ = _setup_sanitation()
    from qsdsan.unit_operations import SludgePasteurization

    sludge = qs.WasteStream('sludge_lpg', H2O=100, OtherSS=20, units='kg/hr')
    biogas = qs.WasteStream('biogas_lpg', CH4=10, units='kg/hr')
    air = qs.WasteStream('air_lpg', phase='g')
    air.imass['CH4'] = 1. # dummy non-empty stream to verify air.empty()
    sp = SludgePasteurization(
        'SP_lpg', ins=(biogas, air, sludge, 'lpg_in'),
        outs=('used_lpg', 'lost_lpg', 'wasted_lpg', 'treated_lpg'),
        if_combustion=False, if_biogas=False,
    )
    sp.run()
    for out in sp.outs[:3]:
        assert out.F_mass == 0.
    assert sp.ins[1].F_mass == 0.

    m_w, m_dm = 100., 20.
    m_w_target = m_dm * sp.target_MC / (1 - sp.target_MC)
    m_we = m_w - m_w_target
    q_d = (m_w * sp.Cp_w + m_dm * sp.Cp_dm) * (sp.temp_pasteurization - sp.sludge_temp) + m_we * sp.l_w
    q_tot = q_d / (1 - sp.heat_loss) / 1e3 * (1 - sp.hhx_heat_recovery)
    assert_allclose(sp.ins[3].imass['LPG'], q_tot / sp.lhv_lpg)


def test_drying_bed_empty_feed_resets_outputs():
    qs, _ = _setup_sanitation()
    from qsdsan.unit_operations import DryingBed

    ws = qs.WasteStream('ws_db_empty')
    db = DryingBed(
        'DB_empty', ins=ws, outs=('sol', 'evap', 'ch4', 'n2o'),
        design_type='unplanted',
        decay_k_COD=3, decay_k_N=3, max_CH4_emission=0.25,
    )
    db.outs[1].imass['H2O'] = 5.
    db.outs[0]._COD = 999.
    db.run()
    assert db.outs[0].F_mass == 0.
    assert db.outs[0]._COD == 0.
    assert db.outs[1].F_mass == 0.


def test_sludge_digester_applies_kwargs():
    qs, _ = _setup_wwt()
    from qsdsan.unit_operations import SludgeDigester

    ws = qs.WasteStream('ws_sd_kw', H2O=1000, X=10, Substrate=5, units='kg/hr')
    sd_default = SludgeDigester('SD_default', ins=ws.copy(), outs=('dig0', 'gas0'))
    sd_kw = SludgeDigester('SD_kw', ins=ws.copy(), outs=('dig1', 'gas1'),
                           freeboard=6.0, T_air=295.15)
    assert sd_kw.freeboard == 6.0
    assert sd_kw.T_air == 295.15
    sd_default.simulate()
    sd_kw.simulate()
    assert sd_kw.design_results['Wall concrete'] > sd_default.design_results['Wall concrete']
