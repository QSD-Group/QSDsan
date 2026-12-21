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

import warnings
import numpy as np
import pytest

def _ensure_impact_items(names):
    import qsdsan as qs
    units_map = {
        'Trucking': 'kg*km',
        'Concrete': 'm3',
        'Excavation': 'm3',
        'ConveyorBelt': 'm',
        'Pump': 'ea',
        'HydronicHeatExchanger': 'ea',
        'OilHeatExchanger': 'ea',
        'CatalyticConverter': 'ea',
        'Compressor_4kW': 'ea',
        'Compressor_300kW': 'ea',
        'HeatingUnit': 'ea',
    }
    for name in names:
        unit = units_map.get(name, 'kg')
        item = qs.ImpactItem.get_item(name)
        if item is None:
            qs.ImpactItem(ID=name, functional_unit=unit)
        elif not item.functional_unit:
            item.functional_unit = unit



def _make_hydrothermal_cmps():
    import qsdsan as qs
    from qsdsan.utils import create_example_components

    ref = create_example_components()

    def _cmp(ID, phase='l', i_C=0., i_N=0., i_P=0., MW=100., locked_state=None, HHV=0.):
        c = qs.Component(
            ID, search_db=False, phase=phase, i_C=i_C, i_N=i_N, i_P=i_P,
            particle_size='Dissolved gas' if phase == 'g' else ('Particulate' if phase == 's' else 'Soluble'),
            degradability='Undegradable', organic=False,
            **({'locked_state': locked_state} if locked_state is not None else {}),
        )
        c.copy_models_from(ref.H2O, names=('V',))
        c._MW = MW
        if HHV:
            c.HHV = HHV
        c.default()
        return c

    H2O = qs.Component('H2O', phase='l', particle_size='Soluble',
                       degradability='Undegradable', organic=False)
    H2O.copy_models_from(ref.H2O)
    H2O.default()

    CH4 = qs.Component('CH4', phase='g', particle_size='Dissolved gas',
                       degradability='Undegradable', organic=True)
    CH4.copy_models_from(ref.CH4)
    CH4.default()

    CO2 = qs.Component('CO2', search_db=False, phase='g', i_C=12.011/44.01,
                       particle_size='Dissolved gas', degradability='Undegradable', organic=False)
    CO2.copy_models_from(ref.H2O, names=('V',))
    CO2._MW = 44.01
    CO2.default()

    C2H6 = _cmp('C2H6', phase='g', i_C=24.022/30.07, MW=30.07)
    C3H8 = _cmp('C3H8', phase='g', i_C=36.033/44.097, MW=44.097)
    H2 = _cmp('H2', phase='g', MW=2.016)
    C = _cmp('C', phase='s', i_C=1., MW=12.011, locked_state='s')
    N = _cmp('N', phase='l', i_N=1., MW=14.007)
    P = _cmp('P', phase='l', i_P=1., MW=30.974)
    cat = _cmp('CHG_catalyst', phase='s', MW=100., locked_state='s')
    htl_gas = _cmp('HTLgas', phase='g', MW=30.)
    htl_aq = _cmp('HTLaqueous', phase='l', MW=100.)
    htl_crude = _cmp('HTLbiocrude', phase='l', MW=200., HHV=7e6)
    htl_char = _cmp('HTLchar', phase='s', MW=100., locked_state='s')
    inert = _cmp('InertGas', phase='g', i_C=0., MW=28.)

    cmps = qs.Components([
        H2O, CH4, CO2, C2H6, C3H8, H2, C, N, P, cat,
        htl_gas, htl_aq, htl_crude, htl_char, inert,
    ])
    cmps.compile()
    cmps.set_synonym('H2O', 'Water')
    qs.set_thermo(cmps)
    _ensure_impact_items(['Stainless_steel'])
    return cmps


def _make_hydroprocessing_cmps():
    import qsdsan as qs
    from qsdsan.utils import create_example_components

    ref = create_example_components()

    def _cmp(ID, phase='l', MW=100., locked_state=None):
        c = qs.Component(
            ID, search_db=False, phase=phase,
            particle_size='Dissolved gas' if phase == 'g' else ('Particulate' if phase == 's' else 'Soluble'),
            degradability='Undegradable', organic=False,
            **({'locked_state': locked_state} if locked_state is not None else {}),
        )
        c.copy_models_from(ref.H2O, names=('V',))
        c._MW = MW
        c.default()
        return c

    H2O = qs.Component('H2O', phase='l', particle_size='Soluble',
                       degradability='Undegradable', organic=False)
    H2O.copy_models_from(ref.H2O)
    H2O.default()

    H2 = _cmp('H2', phase='g', MW=2.016, locked_state='g')
    CO2 = _cmp('CO2', phase='g', MW=44.01)
    CH4 = _cmp('CH4', phase='g', MW=16.043)
    oil = _cmp('Oil', phase='l', MW=150.)
    cat = _cmp('HC_catalyst', phase='s', MW=100., locked_state='s')
    cmps = qs.Components([H2O, H2, CO2, CH4, oil, cat])
    cmps.compile()
    cmps.set_synonym('H2O', 'Water')
    qs.set_thermo(cmps)
    _ensure_impact_items(['Stainless_steel'])
    return cmps


def test_hydrothermal_chg_kodrum_and_htl():
    import qsdsan as qs
    qs.main_flowsheet.clear()
    _make_hydrothermal_cmps()

    # CHG default gas_composition dicts are independent across instances.
    c1 = qs.sanunits.CatalyticHydrothermalGasification('CHG1', ins=('ci1', 'cc1'), outs=('co1', 'cr1'))
    c2 = qs.sanunits.CatalyticHydrothermalGasification('CHG2', ins=('ci2', 'cc2'), outs=('co2', 'cr2'))
    assert c1.gas_composition is not c2.gas_composition

    # Zero carbon feed produces zero gas.
    c1.ins[0].imass['H2O'] = 10.
    c1.run()
    assert c1.outs[0].imass['CH4'] == 0.
    assert c1.outs[0].imass['H2O'] == pytest.approx(10.)

    # Non-carbon gas composition raises ValueError when feed has C.
    c_bad = qs.sanunits.CatalyticHydrothermalGasification(
        'CHG_BAD', ins=(qs.Stream('ci_bad', C=1., H2O=9., units='kg/hr'), 'cc_bad'),
        outs=('co_bad', 'cr_bad'), gas_composition={'InertGas': 1.},
    )
    with pytest.raises(ValueError, match='Carbon fraction'):
        c_bad.run()

    # Excessive gas mass warns and clamps to influent mass.
    c_clamp = qs.sanunits.CatalyticHydrothermalGasification(
        'CHG_CLAMP', ins=(qs.Stream('ci_cl', C=5., H2O=1., units='kg/hr'), 'cc_cl'),
        outs=('co_cl', 'cr_cl'), gas_C_2_total_C=2.0,
    )
    with pytest.warns(UserWarning, match='clamped to influent mass'):
        c_clamp.run()
    assert c_clamp.outs[0].imass['H2O'] == 0.

    # KnockOutDrum scales vessel cost by drum_cost_factor when present, and tolerates missing key.
    kod_pos = qs.sanunits.KnockOutDrum('KOD_P', ins='kip', outs='kop', N=1, V=2.5, drum_cost_factor=1.0)
    if hasattr(type(kod_pos), 'vessel_material_grade') and not hasattr(kod_pos, '_vessel_material_grade'):
        kod_pos.vessel_material_grade = None
    kod_pos._design()
    kod_pos._cost()
    pv_key = 'Pressure vessel' if 'Pressure vessel' in kod_pos.baseline_purchase_costs else f'{kod_pos.vessel_type} pressure vessel'
    base_cost = kod_pos.baseline_purchase_costs[pv_key]
    kod_pos.drum_cost_factor = 2.5
    kod_pos._cost()
    assert kod_pos.baseline_purchase_costs[pv_key] == pytest.approx(base_cost * 2.5)

    kod = qs.sanunits.KnockOutDrum('KOD', ins='ki', outs='ko', N=1, V=0.)
    if hasattr(type(kod), 'vessel_material_grade') and not hasattr(kod, '_vessel_material_grade'):
        kod.vessel_material_grade = None
    kod._design()
    kod._cost()
    kod.baseline_purchase_costs.clear()
    kod.drum_cost_factor = 2.0
    kod.baseline_purchase_costs['Other'] = 100.
    kod.simulate()

    # HTL independent defaults, non-mutated caller F_M, water clamping, Design preserved, zero props.
    user_fm = {'Horizontal pressure vessel': 3.5, 'Vertical pressure vessel': 3.5}
    h1 = qs.sanunits.HydrothermalLiquefaction('HTL1', ins='hf1', outs=('g1', 'a1', 'b1', 'ch1'), F_M=user_fm)
    if hasattr(type(h1), 'vessel_material_grade') and not hasattr(h1, '_vessel_material_grade'):
        h1.vessel_material_grade = None
    h2 = qs.sanunits.HydrothermalLiquefaction('HTL2', ins='hf2', outs=('g2', 'a2', 'b2', 'ch2'))
    assert h1.dw_yields is not h2.dw_yields
    assert h1.F_M is not h2.F_M
    assert user_fm['Horizontal pressure vessel'] == 3.5

    # Water clamping branch when product compositions demand more H2O than feed holds.
    h_clamp = qs.sanunits.HydrothermalLiquefaction(
        'HTL_CL', ins=qs.WasteStream('hf_cl', H2O=1., HTLchar=10., units='kg/hr'),
        outs=('gc', 'ac', 'bc', 'chc'),
        dw_yields={'gas': 0., 'aqueous': 0., 'biocrude': 0., 'char': 1.},
        char_composition={'H2O': 0.5, 'HTLchar': 0.5},
    )
    with pytest.warns(UserWarning, match='Negative water flow'):
        h_clamp.run()
    assert h_clamp.outs[1].imass['Water'] == 0.
    assert h_clamp.biocrude_HHV == 0.

    # Zero feed HHV gives energy_recovery == 0.
    h_zero = qs.sanunits.HydrothermalLiquefaction(
        'HTL_Z', ins=qs.WasteStream('hf_z', H2O=10., units='kg/hr'),
        outs=('gz', 'az', 'bz', 'chz'),
    )
    h_zero.run()
    assert h_zero.energy_recovery == 0.

    # Decorated cost keeps Reactor._design entries (no Design.clear()).
    h1.ins[0].copy_like(qs.WasteStream('hf_ok', H2O=80., HTLbiocrude=20., units='kg/hr'))
    h1.simulate()
    assert 'Wet mass flowrate' in h1.design_results
    assert 'Total volume' in h1.design_results



def test_reactor_init_lca_and_design_guards():
    import qsdsan as qs
    qs.main_flowsheet.clear()
    _make_hydrothermal_cmps()
    _ensure_impact_items(['Stainless_steel'])

    # removesuffix handles 316 and 304 without stripping unrelated trailing digits/letters.
    r316 = qs.sanunits.Reactor('R316', ins=qs.WasteStream('ri1', H2O=10, units='kg/hr'),
                               outs='ro1', N=2, V=0., vessel_material='Stainless steel 316')
    if hasattr(type(r316), 'vessel_material_grade') and not hasattr(r316, '_vessel_material_grade'):
        r316.vessel_material_grade = None
    r316._init_lca()
    assert r316.construction[0].item.ID == 'Stainless_steel'
    r316._design()
    assert r316.design_results['Total volume'] == 0.
    assert r316.design_results['Diameter'] == 0.

    r304 = qs.sanunits.Reactor('R304', ins=qs.WasteStream('ri2', H2O=10, units='kg/hr'),
                               outs='ro2', N=2, V=2.5, vessel_material='Stainless steel 304')
    if hasattr(type(r304), 'vessel_material_grade') and not hasattr(r304, '_vessel_material_grade'):
        r304.vessel_material_grade = None
    r304._init_lca()
    assert r304.construction[0].item.ID == 'Stainless_steel'
    r304._design()
    assert r304.design_results['Total volume'] == pytest.approx(5.0)
    assert r304.design_results['Diameter'] > 0.

    r_aux_no_v = qs.sanunits.Reactor('RA1', ins='ai1', outs='ao1', N=2, V=None, auxiliary=True)
    with pytest.raises(ValueError, match='`V` must be provided'):
        r_aux_no_v._design()

    r_aux_no_n = qs.sanunits.Reactor('RA2', ins='ai2', outs='ao2', N=0, V=None, auxiliary=True)
    with pytest.raises(ValueError, match='`N` and `V` must be provided'):
        r_aux_no_n._design()


def test_hydroprocessing_defaults_overlap_h2_and_dynamic_vwf():
    import qsdsan as qs
    qs.main_flowsheet.clear()
    _make_hydroprocessing_cmps()

    hp1 = qs.sanunits.Hydroprocessing(
        'HP1',
        ins=(qs.Stream('oil1', Oil=10., units='kg/hr'), 'h2_1', 'cat1'),
        outs=('eff1', 'cat_out1'),
        gas_composition={'CO2': 0.5, 'H2': 0.5},
        oil_composition={'Oil': 0.8, 'H2': 0.2},
        aqueous_composition={'H2O': 1.0},
        gas_yield=0.2,
        oil_yield=0.8,
        dynamic_V_wf=True,
    )
    hp2 = qs.sanunits.Hydroprocessing(
        'HP2',
        ins=(qs.Stream('oil2'), 'h2_2', 'cat2'),
        outs=('eff2', 'cat_out2'),
        gas_composition={'CO2': 1.0},
        oil_composition={'Oil': 1.0},
        dynamic_V_wf=True,
    )
    # Default composition dicts are independent across instances.
    hd1 = qs.sanunits.Hydroprocessing(
        'HPD1', ins=(qs.Stream('od1'), 'hd2_1', 'cd1'), outs=('ed1', 'cod1'),
    )
    hd2 = qs.sanunits.Hydroprocessing(
        'HPD2', ins=(qs.Stream('od2'), 'hd2_2', 'cd2'), outs=('ed2', 'cod2'),
    )
    assert hd1.gas_composition is not hd2.gas_composition
    assert hd1.oil_composition is not hd2.oil_composition
    assert hd1.aqueous_composition is not hd2.aqueous_composition

    # Overlapping 'H2' key is accumulated across gas and oil compositions instead of overwritten.
    eff_comp = hp1.eff_composition
    expected_h2_frac = (0.5 * 0.2 + 0.2 * 0.8) / (0.2 + 0.8)
    assert eff_comp['H2'] == pytest.approx(expected_h2_frac)

    hp1.run()
    # H2 in eff_oil must include both eff_composition H2 and H2_wasted.
    base_h2 = hp1.ins[0].F_mass * (1 + hp1.hydrogen_rxned_to_inf_oil) * expected_h2_frac
    h2_wasted = hp1._H2_residual - hp1._H2_recycled
    assert hp1.outs[0].imass['H2'] == pytest.approx(base_h2 + h2_wasted)

    # Exercise dynamic_V_wf=True on active flow and zero-hydrogen_ratio fallback.
    if hasattr(type(hp1), 'vessel_material_grade') and not hasattr(hp1, '_vessel_material_grade'):
        hp1.vessel_material_grade = None
    hp1._design()
    assert 0. < hp1.V_wf <= 0.4
    hp1.hydrogen_ratio = 0.
    hp1._design()
    assert hp1.V_wf == pytest.approx(0.4)

