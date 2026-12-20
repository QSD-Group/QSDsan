#!/usr/bin/env python3
# -*- coding: utf-8 -*-

'''Regression tests for clarifier units and DiffusedAeration.'''

import numpy as np
import pytest
from numpy.testing import assert_allclose


def test_primary_clarifier_bsm2_hrt_and_guards():
    from qsdsan import Components, WasteStream, set_thermo
    from qsdsan.unit_operations.dynamic._clarifier import (
        PrimaryClarifierBSM2, calc_f_i, nCOD,
    )

    cmps = Components.load_default().subgroup(['S_F', 'S_NH4', 'X_OHO', 'H2O'])
    set_thermo(cmps)

    assert nCOD(0.65, 0.85, 0.0) == 0.0
    assert nCOD(0.65, 0.85, -1.0) == 0.0
    assert calc_f_i(0.0, 0.65, 0.1) == 1.0
    assert calc_f_i(0.85, 0.65, 0.0) == 1.0

    # Steady-state solids capture responds to volume (V / Q) instead of t_m.
    ratios = []
    for vol in (3, 9, 30):
        ws = WasteStream(f'ws_{vol}', S_F=10, S_NH4=20, X_OHO=15, H2O=1000)
        pc = PrimaryClarifierBSM2(
            ID=f'PC_{vol}', ins=(ws,), outs=(f'eff_{vol}', f'sl_{vol}'),
            volume=vol, isdynamic=False,
        )
        pc.simulate()
        ratios.append(pc.outs[1].imass['X_OHO'] / ws.imass['X_OHO'])
    assert ratios[0] < ratios[1] < ratios[2]

    # Zero-flow and zero-ratio guards preserve finite mass balance.
    ws0 = WasteStream('ws0')
    pc0 = PrimaryClarifierBSM2(
        ID='PC0', ins=(ws0,), outs=('eff0', 'sl0'), volume=900, isdynamic=False,
    )
    pc0.simulate()
    assert pc0.outs[0].F_mass == 0.0
    assert pc0.outs[1].F_mass == 0.0

    pc0._state = np.zeros(len(cmps) + 1)
    pc0._update_parameters()
    assert_allclose(pc0._sludge[:-1], 1.0)
    assert_allclose(pc0._effluent[:-1], 1.0)

    ws_r0 = WasteStream('ws_r0', S_F=10, S_NH4=20, X_OHO=15, H2O=1000)
    pc_r0 = PrimaryClarifierBSM2(
        ID='PC_r0', ins=(ws_r0,), outs=('eff_r0', 'sl_r0'),
        volume=900, ratio_uf=0.0, isdynamic=False,
    )
    pc_r0.simulate()
    assert_allclose(pc_r0.outs[0].imass['X_OHO'], ws_r0.imass['X_OHO'])
    assert pc_r0.outs[1].imass['X_OHO'] == 0.0
    pc_r0._state = np.append(ws_r0.conc, ws_r0.get_total_flow('m3/d'))
    pc_r0._update_parameters()
    assert_allclose(pc_r0._sludge[:-1], 1.0)
    assert_allclose(pc_r0._effluent[:-1], 1.0)


def test_flat_bottom_circular_clarifier_missing_args_and_flow_balance():
    from qsdsan import WasteStream, process_models as pc, set_thermo
    from qsdsan.unit_operations import FlatBottomCircularClarifier

    cmps = pc.create_asm1_cmps()
    set_thermo(cmps)

    with pytest.raises(RuntimeError):
        FlatBottomCircularClarifier(ID='bad_c', surface_area=None)

    # Infeasible withdrawal (underflow + wastage = 120 > Q_in = 100):
    # _run(), _update_state(), and ODE must conserve total flow consistently.
    ws = WasteStream('inf_fb', S_S=50, X_BH=2000, H2O=100000, units='kg/d')
    ws.set_total_flow(100.0, 'm3/d')
    c = FlatBottomCircularClarifier(
        ID='fb_over', ins=ws, outs=('eff_fb', 'ras_fb', 'was_fb'),
        underflow=80.0, wastage=40.0,
    )
    c._run()
    eff, ras, was = c.outs
    assert_allclose(eff.get_total_flow('m3/d'), 0.0, atol=1e-12)
    assert_allclose(ras.get_total_flow('m3/d'), 100.0 * 80.0 / 120.0, rtol=1e-12)
    assert_allclose(was.get_total_flow('m3/d'), 100.0 * 40.0 / 120.0, rtol=1e-12)

    ws.state = np.append(ws.conc, 100.0)
    c._ins_QC = np.array([ws.state.copy()])
    c._init_state()
    c._update_state()
    assert_allclose(eff.state[-1], 0.0, atol=1e-12)
    assert_allclose(ras.state[-1], 100.0 * 80.0 / 120.0, rtol=1e-12)
    assert_allclose(was.state[-1], 100.0 * 40.0 / 120.0, rtol=1e-12)
    assert_allclose(eff.state[-1] + ras.state[-1] + was.state[-1], 100.0, rtol=1e-12)

    # Check ODE TSS balance under Q_in = 100 < Q_ras + Q_was = 120.
    c._compile_ODE()
    dQC_ins = np.zeros_like(c._ins_QC)
    c._ODE(0.0, c._ins_QC, c._state, dQC_ins)
    n = c._N_layer
    X_in = sum(ws.state[:-1] * cmps.i_mass * cmps.x)
    dM_dt = c._dstate[-n:].sum() * c._A * c._hj
    assert_allclose(dM_dt, 100.0 * X_in - 100.0 * c._state[-1], rtol=1e-9, atol=1e-9)

    # Zero influent flow and zero influent TSS guards.
    ws_empty = WasteStream('inf_fb0')
    c0 = FlatBottomCircularClarifier(
        ID='fb_zero', ins=ws_empty, outs=('eff_fb0', 'ras_fb0', 'was_fb0'),
        underflow=80.0, wastage=40.0,
    )
    c0._run()
    assert all(o.F_mass == 0.0 for o in c0.outs)
    ws_empty.state = np.zeros(len(cmps) + 1)
    c0._ins_QC = np.array([ws_empty.state.copy()])
    c0._init_state()
    c0._update_state()
    assert all(o.state[-1] == 0.0 for o in c0.outs)
    c0._compile_ODE()
    c0._ODE(0.0, c0._ins_QC, c0._state, np.zeros_like(c0._ins_QC))
    assert np.all(np.isfinite(c0._dstate))

    # Zero sludge withdrawal flow.
    c_nosl = FlatBottomCircularClarifier(
        ID='fb_nosl', ins=ws, outs=('eff_ns', 'ras_ns', 'was_ns'),
        underflow=0.0, wastage=0.0,
    )
    c_nosl._run()
    assert_allclose(c_nosl.outs[0].get_total_flow('m3/d'), 100.0, rtol=1e-12)
    assert c_nosl.outs[1].F_mass == 0.0
    assert c_nosl.outs[2].F_mass == 0.0


def test_primary_clarifier_zero_flow_and_cost_idempotent():
    from qsdsan import Components, WasteStream, set_thermo
    from qsdsan.unit_operations import PrimaryClarifier

    cmps = Components.load_default().subgroup(['S_F', 'S_NH4', 'X_OHO', 'H2O'])
    set_thermo(cmps)

    ws = WasteStream('ws_pc', S_F=10, S_NH4=20, X_OHO=15, H2O=1000)
    pc = PrimaryClarifier(
        ID='PC_cost', ins=ws, outs=('eff_pc', 'sl_pc'),
        solids_removal_efficiency=0.6, sludge_flow_rate=ws.F_vol * 24 * 0.3,
    )
    pc.simulate()
    first = pc.power_utility.consumption
    expected = pc.sludge_pump.power_utility.consumption * pc.design_results['Number of clarifiers']
    assert_allclose(first, expected, rtol=1e-12)
    pc._cost()
    assert_allclose(pc.power_utility.consumption, expected, rtol=1e-12)

    ws0 = WasteStream('ws_pc0')
    pc0 = PrimaryClarifier(ID='PC_zero', ins=ws0, outs=('eff_pc0', 'sl_pc0'))
    pc0._design()
    assert pc0.design_results['Hydraulic Retention Time'] == 0.0


def test_diffused_aeration_omega_kla_and_volume():
    from qsdsan import process_models as pc

    pc.create_asm1_cmps()

    # Pressure correction at nonzero elevation matches M&E effective depth formula.
    aer = pc.DiffusedAeration(
        'aer_elev', 'S_O', Q_air=7600, V=1000, d_submergence=3.7, elevation=1600,
    )
    assert_allclose(aer.Omega, 0.847586, rtol=1e-5)

    # Shallow coarse-pore diffuser keeps non-negative effective-depth pressure.
    aer_shallow = pc.DiffusedAeration(
        'aer_shallow', 'S_O', Q_air=7600, V=1000,
        d_submergence=0.0, fine_pore=False, elevation=1600,
    )
    assert_allclose(aer_shallow.Omega, 0.825830, rtol=1e-5)

    # Changing V updates KLa when driven by Q_air.
    aer_v = pc.DiffusedAeration('aer_v', 'S_O', Q_air=7600, V=1000, d_submergence=3.7)
    kla_1000 = aer_v.KLa
    aer_v.V = 2000
    assert_allclose(aer_v.KLa, kla_1000 / 2.0, rtol=1e-12)

    # User-provided KLa is not overwritten when wastewater/temperature factors change.
    aer_u = pc.DiffusedAeration('aer_u', 'S_O', KLa=240, DOsat=8.0, V=1333)
    aer_u.alpha = 0.8
    assert_allclose(aer_u.KLa, 240.0, rtol=1e-12)
    aer_u.T_water = 298.15
    assert_allclose(aer_u.KLa, 240.0, rtol=1e-12)
    aer_u.V = 2000
    assert_allclose(aer_u.KLa, 240.0, rtol=1e-12)
