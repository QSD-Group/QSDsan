#!/usr/bin/env python3
# -*- coding: utf-8 -*-

'''
QSDsan: Quantitative Sustainable Design for sanitation and resource recovery systems

Unit tests covering static unit-operation fixes in PR #170.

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


def _make_sanitation_cmps():
    '''Build a self-contained Components set covering biogenic, g2rt, toilet,
    excretion, lagoon, sedimentation, and trucking unit operations.'''
    import qsdsan as qs
    from qsdsan.utils import create_example_components

    ref = create_example_components()

    def _cmp(ID, phase='l', particle_size='Soluble', degradability='Undegradable',
             organic=False, i_COD=0., i_C=0., i_N=0., i_P=0., i_K=0., i_Mg=0.,
             i_Ca=0., MW=None, formula=None, locked_state=None):
        c = qs.Component(
            ID,
            search_db=False,
            phase=phase,
            particle_size=particle_size,
            degradability=degradability,
            organic=organic,
            formula=formula,
            i_COD=i_COD,
            i_C=0. if formula else i_C,
            i_N=0. if formula else i_N,
            i_P=0. if formula else i_P,
            i_K=0. if formula else i_K,
            i_Mg=0. if formula else i_Mg,
            i_Ca=0. if formula else i_Ca,
            **({'locked_state': locked_state} if locked_state is not None else {}),
        )
        c.copy_models_from(ref.H2O, names=('V',))
        if MW is not None and not c.formula:
            c._MW = MW
        c.default()
        return c

    # Use thermosteam-known formulas/IDs only where clean; custom species stay safe.
    H2O = qs.Component('H2O', phase='l', particle_size='Soluble',
                       degradability='Undegradable', organic=False)
    H2O.copy_models_from(ref.H2O)
    H2O.default()

    # Copy common gas/liquid species directly from thermosteam reference when possible.
    def _ref_or_custom(ID, **kwargs):
        if ID in ref:
            c = ref[ID].copy(ID)
            for k, v in kwargs.items():
                if k in ('MW', 'phase') or (c.formula and k.startswith('i_')):
                    continue
                setattr(c, k, v)
            return c
        return _cmp(ID, **kwargs)

    cmps_list = [
        H2O,
        _cmp('C', phase='s', particle_size='Particulate', i_C=1., MW=12.011, locked_state='s'),
        _cmp('N', phase='l', particle_size='Soluble', i_N=1., MW=14.007),
        _cmp('P', phase='l', particle_size='Soluble', i_P=1., MW=30.974),
        _cmp('K', phase='l', particle_size='Soluble', i_K=1., MW=39.098),
        _cmp('Mg', phase='l', particle_size='Soluble', i_Mg=1., MW=24.305),
        _cmp('Ca', phase='l', particle_size='Soluble', i_Ca=1., MW=40.078),
        _cmp('NH3', phase='l', particle_size='Soluble', i_N=14.007/17.031, MW=17.031),
        _cmp('NonNH3', phase='l', particle_size='Soluble', i_N=1., MW=14.007),
        _cmp('OtherSS', phase='s', particle_size='Particulate', locked_state='s', MW=100.),
        _cmp('sCOD', phase='l', particle_size='Soluble', degradability='Readily',
             organic=True, i_COD=1., MW=32.),
        _cmp('xCOD', phase='s', particle_size='Particulate', degradability='Slowly',
             organic=True, i_COD=1., MW=32., locked_state='s'),
        _cmp('Tissue', phase='s', particle_size='Particulate', organic=True,
             i_COD=1.0, MW=100., locked_state='s'),
        _cmp('WoodAsh', phase='s', particle_size='Particulate', locked_state='s', MW=100.),
        _cmp('WoodPellet', phase='s', particle_size='Particulate', organic=True,
             i_C=0.45, MW=100., locked_state='s'),
        _cmp('Struvite', phase='s', particle_size='Particulate',
             i_N=14.007/245.41, i_P=30.974/245.41, i_Mg=24.305/245.41,
             MW=245.41, locked_state='s'),
        _cmp('HAP', phase='s', particle_size='Particulate',
             i_P=3*30.974/502.31, i_Ca=5*40.078/502.31,
             MW=502.31, locked_state='s'),
        _cmp('MagnesiumHydroxide', phase='s', particle_size='Particulate',
             i_Mg=24.305/58.32, MW=58.32, locked_state='s'),
        _cmp('MagnesiumCarbonate', phase='s', particle_size='Particulate',
             i_Mg=24.305/84.31, MW=84.31, locked_state='s'),
        _cmp('FilterBag', phase='s', particle_size='Particulate', MW=1., locked_state='s'),
        _cmp('Polyacrylamide', phase='s', particle_size='Particulate', MW=100., locked_state='s'),
        _ref_or_custom('N2O', phase='g', particle_size='Dissolved gas', i_N=28.014/44.013, MW=44.013),
        _ref_or_custom('CH4', phase='g', particle_size='Dissolved gas', organic=True, i_COD=4., MW=16.043),
        _ref_or_custom('CO2', phase='g', particle_size='Dissolved gas', i_C=12.011/44.01, MW=44.01),
        _ref_or_custom('O2', phase='g', particle_size='Dissolved gas', MW=31.999),
        _ref_or_custom('N2', phase='g', particle_size='Dissolved gas', MW=28.014),
        _ref_or_custom('NO', phase='g', particle_size='Dissolved gas', MW=30.006),
        _ref_or_custom('SO2', phase='g', particle_size='Dissolved gas', MW=64.066),
    ]
    cmps = qs.Components(cmps_list)
    cmps.compile()
    cmps.set_synonym('H2O', 'Water')
    qs.set_thermo(cmps)
    _ensure_impact_items([
        'StainlessSteel', 'Steel', 'ElectricMotor', 'Electronics',
        'HydronicHeatExchanger', 'Pump', 'OilHeatExchanger', 'CatalyticConverter',
        'PVC', 'Polyethylene', 'Aluminum', 'WoodPellet', 'ConveyorBelt', 'Fan',
        'GFRPlastic', 'NylonGlassFilled', 'CastingBrass', 'Compressor_4kW',
        'Compressor_300kW', 'Plastic', 'Excavation', 'Concrete', 'Trucking',
    ])
    return cmps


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


# =============================================================================
# Biogenic refinery units
# =============================================================================

def test_biogenic_refinery_carbonizer_base_temp_and_npk():
    import qsdsan as qs
    qs.main_flowsheet.clear()
    _make_sanitation_cmps()
    qs.ImpactItem.get_item('ElectricMotor').functional_unit = 'ea'

    waste = qs.WasteStream('br_waste', H2O=10, C=5, N=2, P=1, K=0.5, OtherSS=20, units='kg/hr')
    u = qs.sanunits.BiogenicRefineryCarbonizerBase(
        'BRCB', ins=waste, outs=('biochar', 'gas', 'N2O'),
        include_construction=True,
    )
    u.simulate()
    biochar, gas, _ = u.outs

    assert gas.T == pytest.approx(u.pyrolysis_temp + 273.15)
    for el in ('N', 'P', 'K'):
        expected = waste.imass[el] * (1 - getattr(u, f'pyrolysis_{el}_loss'))
        assert biochar.imass[el] == pytest.approx(expected)
    assert biochar.imass['OtherSS'] >= 0.

    # Force C + NPK > biochar_prcd to cover OtherSS clamping to 0.
    u.biochar_production_rate = 0.01
    u.simulate()
    assert u.outs[0].imass['OtherSS'] == 0.


def test_biogenic_refinery_grinder_zero_and_normal_flow():
    import qsdsan as qs
    qs.main_flowsheet.clear()
    _make_sanitation_cmps()

    empty = qs.WasteStream('empty_g')
    u0 = qs.sanunits.BiogenicRefineryGrinder('BRG0', ins=empty, outs='out0')
    u0.run()
    assert u0.outs[0].F_mass == 0.

    wet = qs.WasteStream('wet_g', H2O=90, OtherSS=10, units='kg/hr')
    wet._COD = 5000.
    u = qs.sanunits.BiogenicRefineryGrinder('BRG', ins=wet, outs='out', moisture_content_out=0.5)
    u.run()
    out = u.outs[0]
    assert out.F_vol > 0
    assert out._COD * out.F_vol == pytest.approx(wet.COD * wet.F_vol)


def test_biogenic_refinery_hhx_ohx_pollution_control_temps():
    import qsdsan as qs
    qs.main_flowsheet.clear()
    _make_sanitation_cmps()
    qs.ImpactItem.get_item('ElectricMotor').functional_unit = 'ea'

    gas_in = qs.WasteStream('hot_gas', N2=10, phase='g', units='kg/hr')
    hhx = qs.sanunits.BiogenicRefineryHHX('HHX', ins=gas_in, outs='hhx_out')
    hhx.run()
    assert hhx.outs[0].T == pytest.approx(hhx.hhx_temp + 273.15)
    assert hhx.outs[0].phase == 'g'

    ohx = qs.sanunits.BiogenicRefineryOHX('OHX', ins=hhx.outs[0], outs='ohx_out')
    ohx.run()
    assert ohx.outs[0].T == pytest.approx(ohx.ohx_temp + 273.15)
    assert ohx.outs[0].phase == 'g'

    n2o_in = qs.WasteStream('n2o_in', N2O=2.0, phase='g', units='kg/hr')
    pcd = qs.sanunits.BiogenicRefineryPollutionControl(
        'PCD', ins=(ohx.outs[0], n2o_in), outs=('pcd_gas', 'pcd_n2o'),
    )
    pcd.run()
    assert pcd.outs[0].imass['N2'] == pytest.approx(10.0)
    assert pcd.outs[0].T == pytest.approx(pcd.catalyst_temp + 273.15)
    assert pcd.outs[1].imass['N2O'] == pytest.approx(1.8)


def test_biogenic_refinery_hhx_dryer_zero_and_cod_conversion():
    import qsdsan as qs
    qs.main_flowsheet.clear()
    _make_sanitation_cmps()

    empty = qs.WasteStream('empty_d')
    heat = qs.WasteStream('heat_d', N2=1, phase='g', units='kg/hr')
    n2o = qs.WasteStream('stale_n2o', N2O=5, phase='g', units='kg/hr')
    ch4 = qs.WasteStream('stale_ch4', CH4=3, phase='g', units='kg/hr')
    u0 = qs.sanunits.BiogenicRefineryHHXdryer(
        'DRY0', ins=(empty, heat), outs=('out0', n2o, ch4),
    )
    u0.run()
    assert n2o.F_mass == 0.
    assert ch4.F_mass == 0.

    waste = qs.WasteStream('wet_d', H2O=80, OtherSS=20, N=2, units='kg/hr')
    waste._COD = 10000.
    u = qs.sanunits.BiogenicRefineryHHXdryer(
        'DRY', ins=(waste, heat.copy('heat_d2')), outs=('out', 'n2o', 'ch4'),
        moisture_content_out=0.35,
    )
    u.run()
    out, _, ch4_out = u.outs
    co2_loss = u.drying_CO2_emissions * u.carbon_COD_ratio * waste.COD * waste.F_vol / 1000
    ch4_loss = ch4_out.imass['CH4']
    c_loss_cod = (co2_loss/44*12 + ch4_loss/16*12) / u.carbon_COD_ratio * 1e3
    # Match volume at the point waste_out._COD is computed (before N loss adjustment).
    chk = waste.copy('wet_d_chk')
    ts_in = waste.F_mass - waste.imass['H2O']
    chk.imass['H2O'] = ts_in / (1 - 0.35) * 0.35
    expected_cod = (waste.COD * waste.F_vol - c_loss_cod) / chk.F_vol
    assert out._COD == pytest.approx(expected_cod)

    # Zero carbon_COD_ratio branch avoids division by zero.
    u.carbon_COD_ratio = 0.
    u.run()
    assert u.outs[0]._COD == pytest.approx(waste.COD * waste.F_vol / chk.F_vol)


def test_biogenic_refinery_screw_press_branches():
    import qsdsan as qs
    qs.main_flowsheet.clear()
    _make_sanitation_cmps()

    # Empty influent hits zero cake mass branch cleanly.
    u0 = qs.sanunits.BiogenicRefineryScrewPress(
        'SP0', ins=(qs.WasteStream('w0'), qs.WasteStream('p0')), outs=('l0', 'c0'),
    )
    u0.run()
    assert u0.outs[1].F_mass == 0.

    # Normal wet feed conserves COD across cake and liquid.
    waste = qs.WasteStream('sp_w', H2O=90, OtherSS=10, sCOD=1, units='kg/hr')
    u = qs.sanunits.BiogenicRefineryScrewPress(
        'SP', ins=(waste, qs.WasteStream('sp_p')), outs=('sp_l', 'sp_c'),
        cake_solids_TS=0.3,
    )
    u.run()
    liq, cake = u.outs
    assert liq.imass['H2O'] >= 0.
    assert cake.imass['H2O'] > 0.
    assert cake._COD is not None and cake._COD > 0.
    assert liq._COD is not None and liq._COD > 0.

    # Dry feed forces liq_water < 0 clamping and warning.
    dry = qs.WasteStream('sp_dry', H2O=1, OtherSS=50, units='kg/hr')
    u_dry = qs.sanunits.BiogenicRefineryScrewPress(
        'SP_DRY', ins=(dry, qs.WasteStream('sp_pd')), outs=('sp_ld', 'sp_cd'),
        cake_solids_TS=0.2,
    )
    with pytest.warns(UserWarning, match='Negative water content'):
        u_dry.run()
    assert u_dry.outs[0].imass['H2O'] == 0.
    assert u_dry.outs[1].imass['H2O'] == pytest.approx(1.)


def test_biogenic_refinery_struvite_precipitation():
    import qsdsan as qs
    qs.main_flowsheet.clear()
    _make_sanitation_cmps()

    # Invalid Mg_molar_split raises ValueError.
    bad = qs.sanunits.BiogenicRefineryStruvitePrecipitation(
        'STR_BAD',
        ins=(qs.WasteStream('sw0', H2O=10, P=1, NH3=1, units='kg/hr'), 'mh0', 'mc0', 'bf0'),
        outs=('tr0', 'st0'),
        Mg_molar_split=(0, 0),
    )
    with pytest.raises(ValueError, match='Mg_molar_split'):
        bad.run()

    # NH3-limited feed caps P recovered at available NH3 (1:1 mol/mol) and clears stale struvite.
    waste = qs.WasteStream('sw', H2O=100, units='kg/hr')
    waste.imol['P'] = 10.
    waste.imol['NH3'] = 2.
    waste.imol['K'] = 4.
    stale_struvite = qs.WasteStream('st', OtherSS=99, units='kg/hr')
    u = qs.sanunits.BiogenicRefineryStruvitePrecipitation(
        'STR',
        ins=(waste, 'mh', 'mc', 'bf'),
        outs=('tr', stale_struvite),
        Mg_molar_split=(0.6, 0.4),
    )
    u.run()
    treated, struvite = u.outs
    assert struvite.imass['OtherSS'] == 0.
    assert struvite.imol['Struvite'] == pytest.approx(2.)
    assert treated.imol['NH3'] == pytest.approx(0.)
    assert treated.imol['P'] == pytest.approx(8.)
    assert struvite.imol['K'] == pytest.approx(waste.imol['K'] * u.K_rec)
    assert treated.imol['K'] == pytest.approx(waste.imol['K'] * (1 - u.K_rec))


# =============================================================================
# G2RT units
# =============================================================================

def test_g2rt_mscwo_gas_reactor_and_concentrator_solid_ash():
    import qsdsan as qs
    qs.main_flowsheet.clear()
    _make_sanitation_cmps()
    qs.ImpactItem.get_item('ElectricMotor').functional_unit = 'kg'

    # mSCWOGasModule with include_construction=True and False, plus power_kW lazy design.
    air = qs.WasteStream('air_in', N2=0.79, O2=0.21, phase='g', units='kg/hr')
    gas_mod = qs.sanunits.mSCWOGasModule('GM', ins=air, outs='air_out', include_construction=True)
    gas_mod.run()
    assert gas_mod.power_kW > 0.
    gas_mod._design()
    gas_mod._cost()
    assert gas_mod.design_results['StainlessSteel'] == pytest.approx(gas_mod.stainless_steel_weight)
    assert gas_mod.construction[2].quantity == pytest.approx(gas_mod.stainless_steel_weight)

    gas_mod_no_c = qs.sanunits.mSCWOGasModule(
        'GM_NC', ins=air.copy('air_in2'), outs='air_out2', include_construction=False,
    )
    gas_mod_no_c.run()
    gas_mod_no_c._design()
    assert 'StainlessSteel' not in gas_mod_no_c.design_results

    # mSCWOReactorModule -> mSCWOConcentratorModule with solid ash stream (phase='s').
    feces = qs.WasteStream(
        'feces', H2O=10, sCOD=1.0, xCOD=2.0, NH3=0.5, NonNH3=0.5,
        P=0.2, K=0.3, OtherSS=1.0, units='kg/hr',
    )
    rx = qs.sanunits.mSCWOReactorModule(
        'RX', ins=(gas_mod.outs[0], feces), outs=('rx_gas', 'rx_n2o', 'rx_liq', 'rx_ash'),
    )
    rx.run()
    _, rx_n2o, rx_liq, rx_ash = rx.outs
    expected_n2o = (feces.imass['NH3'] + feces.imass['NonNH3']) / 14 * 44 / 2 * rx.N2O_nitrogen_fraction
    assert rx_n2o.imass['N2O'] == pytest.approx(expected_n2o)
    assert rx_liq.imass['P'] == 0.
    assert rx_liq.imass['K'] == pytest.approx(feces.imass['K'] * (1 - rx.K_loss))
    assert rx_ash.phase == 's'
    assert rx_ash.imass['xCOD'] > 0.

    ro_waste = qs.WasteStream('ro_w', H2O=5, sCOD=0.5, NH3=0.2, P=0.05, K=0.05, units='kg/hr')
    conc = qs.sanunits.mSCWOConcentratorModule(
        'CONC',
        ins=(ro_waste, rx_liq, rx_ash),
        outs=('cw_out', 'cw_exc', 'cw_n2o', 'cw_ch4', 'cw_nh3', 'cw_vap'),
        user_scale_up=4,
    )
    conc.run()
    conc._design()
    conc._cost()
    tot_cod_g = (
        ro_waste.COD * ro_waste.F_vol
        + rx_liq.COD * rx_liq.F_vol
        + rx_ash.composite('COD', flow=True) * 1e3
    )
    expected_ch4 = conc.drying_CH4_emissions * conc.carbon_COD_ratio * tot_cod_g / 1000
    assert conc.outs[3].imass['CH4'] == pytest.approx(expected_ch4)
    assert conc.drying_CO2_to_air == pytest.approx(
        conc.drying_CO2_emissions * conc.carbon_COD_ratio * tot_cod_g / 1000
    )
    assert conc.baseline_purchase_costs['Pump'] == pytest.approx(
        conc.pump_purchase_cost * conc.design_results['Pump'] * conc.price_ratio
    )
    tot_nh3_in = ro_waste.imass['NH3'] + rx_liq.imass['NH3'] + rx_ash.imass['NH3']
    assert conc.outs[0].imass['NH3'] == pytest.approx(tot_nh3_in * (1 - conc.drying_NH3_emissions))


def test_g2rt_vr_units_controls_and_separators():
    import qsdsan as qs
    qs.main_flowsheet.clear()
    _make_sanitation_cmps()
    qs.ImpactItem.get_item('ElectricMotor').functional_unit = 'kg'

    # VolumeReductionCombustor: C->K gas.T and service_factor applied in total_equipment.
    cakes = qs.WasteStream(
        'vr_cakes', H2O=2, sCOD=1, xCOD=3, NH3=0.5, NonNH3=0.5,
        P=0.2, K=0.2, OtherSS=5, units='kg/hr',
    )
    comb = qs.sanunits.VolumeReductionCombustor(
        'VRC',
        ins=(cakes, 'pellets', 'comb_air'),
        outs=('ash', 'gas', 'ch4', 'n2o', 'no', 'so2', 'nh3'),
        if_sludge_service=True,
        ppl=240,
    )
    comb.simulate()
    assert comb.outs[1].T == pytest.approx(comb.combustion_temperature + 273.15)
    expected_eq = comb.combustor_cost * comb.price_ratio * (240 / 120)
    expected_opex = (
        expected_eq * comb.material_replacement_cost / (365 * 24)
        + comb._calc_replacement_cost()
        + comb._calc_maintenance_labor_cost()
    )
    assert comb.add_OPEX['Additional OPEX'] == pytest.approx(expected_opex)

    # FWMixer clamps tap_water H2O at 0 when RO permeate exceeds target flush water.
    ro_perm = qs.WasteStream('ro_perm', H2O=1000, units='kg/hr')
    fwm = qs.sanunits.FWMixer('FWM', ins=('tap', ro_perm), outs='flush', N_tot_user=6)
    fwm.run()
    assert fwm.ins[0].imass['H2O'] == 0.

    # VRpasteurization uses CSV defaults when None, honors overrides, and populates _design().
    vrp_default = qs.sanunits.VRpasteurization(
        'VRP0', ins=qs.WasteStream('vs0', H2O=10, OtherSS=2, units='kg/hr'), outs='vso0',
    )
    vrp = qs.sanunits.VRpasteurization(
        'VRP', ins=qs.WasteStream('vs1', H2O=10, OtherSS=2, units='kg/hr'), outs='vso1',
        heat_loss=20., solids_inlet_temp=30., temp_pasteurization=80.,
    )
    assert vrp.heat_loss == 20.
    assert vrp.solids_inlet_temp == 30.
    assert vrp.temp_pasteurization == 80.
    assert vrp_default.temp_pasteurization != 80. or vrp_default.solids_inlet_temp != 30.
    vrp.simulate()
    assert vrp.design_results['StainlessSteel'] == pytest.approx(vrp.stainless_steel_weight)
    assert vrp.construction[0].quantity == pytest.approx(vrp.stainless_steel_weight)

    # VolumeReductionFilterPress accepts init without invalid kwarg and uses TS_out.
    fp_in = qs.WasteStream('fp_in', H2O=80, OtherSS=10, sCOD=1, units='kg/hr')
    fp = qs.sanunits.VolumeReductionFilterPress('VRFP', ins=fp_in, outs=('sup', 'cake'))
    fp.simulate()
    sup, cake = fp.outs
    ts_out = cake.imass[fp.solids].sum()
    mc_out = fp.moisture_content_out / 100
    assert cake.imass['H2O'] == pytest.approx(ts_out / (1 - mc_out) * mc_out)
    assert sup.F_mass + cake.F_mass == pytest.approx(fp_in.F_mass)

    # VRConcentrator avoids double user_scale_up**0.6 scaling on pump cost.
    vrc_in = qs.WasteStream('vrc_in', H2O=20, OtherSS=2, sCOD=1, NH3=0.5, P=0.1, K=0.1, units='kg/hr')
    vrc = qs.sanunits.VRConcentrator(
        'VRCONC', ins=vrc_in, outs=('vc_o', 'vc_e', 'vc_n2o', 'vc_ch4', 'vc_nh3', 'vc_v'),
        user_scale_up=4,
    )
    vrc.simulate()
    assert vrc.baseline_purchase_costs['Pump'] == pytest.approx(
        vrc.pump_purchase_cost * vrc.design_results['Pump'] * vrc.price_ratio
    )

    # VRdryingtunnel sets gas phase on all four gas outlets.
    dt = qs.sanunits.VRdryingtunnel(
        'VRDT',
        ins=(qs.WasteStream('dt_a', H2O=5, OtherSS=5, sCOD=1, NH3=0.2, units='kg/hr'),
             qs.WasteStream('dt_b', H2O=1, OtherSS=1, units='kg/hr')),
        outs=('dt_cake', 'dt_n2o', 'dt_ch4', 'dt_nh3', 'dt_vap'),
    )
    dt.run()
    assert all(s.phase == 'g' for s in dt.outs[1:])

    # G2RTControls replacement cost and power_kW.
    ctrl = qs.sanunits.G2RTControls('CTRL')
    ctrl._cost()
    expected_rep = (
        ctrl.PLC_quantities * ctrl.programmable_logic_controller_cost / ctrl.control_system_PLC_lifetime
        + ctrl.sensors_cost / ctrl.control_sensor_lifetime
    ) / (365 * 24) * ctrl.price_ratio
    assert ctrl._calc_replacement_cost() == pytest.approx(expected_rep)
    assert ctrl.power_kW == pytest.approx(ctrl.power_utility.rate)

    # G2RTSolidsSeparation and G2RTBeltSeparation write to constr[3] without overwriting earlier items.
    ss = qs.sanunits.G2RTSolidsSeparation(
        'G2SS',
        ins=(qs.WasteStream('ss_w', H2O=10, OtherSS=2, units='kg/hr'),
             qs.WasteStream('ss_f', H2O=5, units='kg/hr')),
        outs=('ss_l', 'ss_s'),
        user_scale_up=4,
    )
    ss.simulate()
    assert ss.construction[1].quantity == pytest.approx(ss.polyethylene_weight)
    assert ss.construction[3].quantity == pytest.approx(4 ** 0.6)

    bs = qs.sanunits.G2RTBeltSeparation(
        'G2BS',
        ins=(qs.WasteStream('bs_l', H2O=10, OtherSS=1, units='kg/hr'),
             qs.WasteStream('bs_s', H2O=2, OtherSS=2, units='kg/hr')),
        outs=('bs_lo', 'bs_so'),
    )
    bs.simulate()
    assert bs.construction[2].quantity == 0.
    assert bs.construction[3].quantity == pytest.approx(bs.polyethylene_weight)

    # G2RTUltrafiltration caps solid_stream sCOD at waste_in sCOD.
    uf = qs.sanunits.G2RTUltrafiltration(
        'G2UF',
        ins=qs.WasteStream('uf_in', H2O=10, sCOD=1, OtherSS=2, units='kg/hr'),
        outs=('uf_l', 'uf_rec', 'uf_dis'),
        water_recovery_rate=20.,
        sCOD_removal=90.,
    )
    uf.run()
    assert uf.outs[0].imass['sCOD'] >= 0.
    assert (uf.outs[1].imass['sCOD'] + uf.outs[2].imass['sCOD']) == pytest.approx(1.)


# =============================================================================
# Hydrothermal units
# =============================================================================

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


# =============================================================================
# Toilet units
# =============================================================================

def test_toilet_emptying_reinvented_pit_latrine_and_uddt():
    import qsdsan as qs
    qs.main_flowsheet.clear()
    _make_sanitation_cmps()

    # Toilet.get_emptying_emission uses N removed for N2O, not COD removed.
    ws = qs.WasteStream('emp_w', H2O=100, NH3=1.0, sCOD=10.0, units='kg/hr')
    ch4 = qs.WasteStream('emp_ch4', phase='g')
    n2o = qs.WasteStream('emp_n2o', phase='g')
    expected_n_rmvd = ws.TN * (1 - 0.5) / 1e3 * ws.F_vol
    expected_cod_rmvd = ws.COD * (1 - 0.5) / 1e3 * ws.F_vol
    qs.sanunits.Toilet.get_emptying_emission(ws, ch4, n2o, empty_ratio=0.5, CH4_factor=0.2, N2O_factor=0.1)
    assert ch4.imass['CH4'] == pytest.approx(expected_cod_rmvd * 0.2)
    assert n2o.imass['N2O'] == pytest.approx(expected_n_rmvd * 0.1)

    # ReinventedToilet subclass (MURT) zero-volume guard.
    rt = qs.sanunits.MURT(
        'RT0',
        ins=(qs.WasteStream('rt_u'), qs.WasteStream('rt_f'),
             'rt_tp', 'rt_fw', 'rt_cw', 'rt_des'),
        outs=('rt_o', 'rt_ch4', 'rt_n2o'),
        if_toilet_paper=False, if_flushing=False, if_cleansing=False,
        if_desiccant=False, if_air_emission=True,
        COD_removal=0.5, MCF_decay=0.8, max_CH4_emission=0.25,
        N_removal=0.1, N2O_EF_decay=0.005,
    )
    rt.run()
    assert rt.outs[0].F_mass == 0.

    # PitLatrine clears stale leachate in both if_leaching True and False, handles zero volume.
    stale_leach = qs.WasteStream('stale_l', OtherSS=50., units='kg/hr')
    pl_off = qs.sanunits.PitLatrine(
        'PL_OFF',
        ins=(qs.WasteStream('pl_u0'), qs.WasteStream('pl_f0'),
             'pl_tp0', 'pl_fw0', 'pl_cw0', 'pl_des0'),
        outs=('pl_m0', stale_leach, 'pl_ch4_0', 'pl_n2o_0'),
        if_toilet_paper=False, if_flushing=False, if_cleansing=False,
        if_desiccant=False, if_leaching=False, if_air_emission=True,
        COD_removal=0.5, MCF_decay=0.8, max_CH4_emission=0.25,
        N_removal=0.1, N2O_EF_decay=0.005,
    )
    pl_off.run()
    assert stale_leach.F_mass == 0.

    stale_leach2 = qs.WasteStream('stale_l2', OtherSS=50., units='kg/hr')
    pl_on = qs.sanunits.PitLatrine(
        'PL_ON',
        ins=(qs.WasteStream('pl_u1', H2O=10, NH3=1, units='kg/hr'),
             qs.WasteStream('pl_f1', H2O=5, sCOD=2, units='kg/hr'),
             'pl_tp1', 'pl_fw1', 'pl_cw1', 'pl_des1'),
        outs=('pl_m1', stale_leach2, 'pl_ch4_1', 'pl_n2o_1'),
        if_toilet_paper=False, if_flushing=False, if_cleansing=False,
        if_desiccant=False, if_leaching=True, if_air_emission=True,
        COD_removal=0.5, MCF_decay=0.8, max_CH4_emission=0.25,
        N_removal=0.1, N2O_EF_decay=0.005,
    )
    pl_on.run()
    assert stale_leach2.imass['OtherSS'] == 0.

    # UDDT: zero-volume guard + struvite concentration-based Ksp root + zero-NH3 treatment + desiccant.
    uddt_zero = qs.sanunits.UDDT(
        'UDDT0',
        ins=(qs.WasteStream('u_z'), qs.WasteStream('f_z'),
             'u_tp0', 'u_fw0', 'u_cw0', 'u_des0'),
        outs=('l0', 's0', 'st0', 'h0', 'c0', 'n0'),
        if_toilet_paper=False, if_flushing=False, if_cleansing=False,
        if_prep_loss=True, if_treatment=True, if_desiccant=True,
        COD_removal=0.5, MCF_decay=0.8, max_CH4_emission=0.25,
        N_removal=0.1, N2O_EF_decay=0.005,
    )
    uddt_zero.run()
    assert uddt_zero.outs[2].F_mass == 0.
    assert uddt_zero.treatment_tau == 0
    assert uddt_zero.treatment_V == 0

    # Zero-NH3 urine triggers NH3_conc == 0 branch.
    uddt_no_nh3 = qs.sanunits.UDDT(
        'UDDT_N0',
        ins=(qs.WasteStream('u_n0', H2O=10, units='kg/hr'),
             qs.WasteStream('f_n0', H2O=2, OtherSS=1, units='kg/hr'),
             'u_tpn', 'u_fwn', 'u_cwn', 'u_desn'),
        outs=('ln', 'sn', 'stn', 'hn', 'cn', 'nn'),
        if_toilet_paper=False, if_flushing=False, if_cleansing=False,
        if_prep_loss=True, if_treatment=True, if_desiccant=True, fec_moi_red_rate=0.,
        COD_removal=0.5, MCF_decay=0.8, max_CH4_emission=0.25,
        N_removal=0.1, N2O_EF_decay=0.005,
    )
    uddt_no_nh3.run()
    assert uddt_no_nh3.treatment_tau == 0
    assert uddt_no_nh3.treatment_V == 0

    # Active struvite precipitation satisfies Ksp in mol/L = kmol/m3.
    ur = qs.WasteStream('u_act', H2O=100, units='kg/hr')
    ur.imol['NH3'] = 0.01
    ur.imol['P'] = 0.005
    ur.imol['Mg'] = 0.004
    fec = qs.WasteStream('f_act', H2O=5, OtherSS=2, sCOD=1, units='kg/hr')
    uddt = qs.sanunits.UDDT(
        'UDDT_ACT',
        ins=(ur, fec, 'u_tpa', 'u_fwa', 'u_cwa', 'u_desa'),
        outs=('la', 'sa', 'sta', 'ha', 'ca', 'na'),
        if_toilet_paper=False, if_flushing=False, if_cleansing=False,
        if_air_emission=False, if_prep_loss=True, if_treatment=True, if_desiccant=True,
    )
    uddt.run()
    liq_out, _, struv_out, _, _, _ = uddt.outs
    x_mol = struv_out.imol['Struvite']
    assert x_mol > 0.
    vol = liq_out.F_vol
    iap = (
        (liq_out.imol['NH3'] / vol)
        * (liq_out.imol['P'] / vol)
        * (liq_out.imol['Mg'] / vol)
    )
    assert np.isclose(iap, 10 ** (-uddt.struvite_pKsp), rtol=1e-4)
    assert uddt.treatment_tau > 0.
    assert uddt.treatment_V > 0.


# =============================================================================
# Reactor, hydroprocessing, lagoon, trucking, excretion, sedimentation
# =============================================================================

def test_reactor_init_lca_and_design_guards():
    import qsdsan as qs
    qs.main_flowsheet.clear()
    _make_sanitation_cmps()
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


def test_lagoon_and_trucking_guards():
    import qsdsan as qs
    qs.main_flowsheet.clear()
    _make_sanitation_cmps()

    lag = qs.sanunits.Lagoon(
        'LAG', ins=qs.WasteStream('li'), outs=('lo', 'lc', 'ln'),
        tau=2., N_lagoon=2, MCF_decay=0.8, max_CH4_emission=0.25, N2O_EF_decay=0.005,
    )
    lag.run()
    assert lag.outs[0]._COD == 0.
    lag.flow_rate = 100.
    assert lag.lagoon_V == pytest.approx(100.)

    tr = qs.sanunits.Trucking(
        'TRK', ins=qs.WasteStream('tw', H2O=10, units='kg/hr'), outs=('tt', 'tl'),
        if_material_loss=True, load=0.,
    )
    with pytest.raises(ValueError, match='`load` must be positive'):
        tr._design()
    tr.loss_ratio = {'H2O': 0.1}
    assert tr._loss_ratio_type == 'dict'
    with pytest.raises(TypeError):
        tr.loss_ratio = ['invalid']


def test_excretion_and_sedimentation_guards():
    import qsdsan as qs
    qs.main_flowsheet.clear()
    _make_sanitation_cmps()

    exc = qs.sanunits.Excretion(
        'EXC', outs=('ur', 'fec'),
        N_ur=0., P_ur=0., K_ur=0., ur_exc=0., fec_exc=0.,
        N_exc=0., P_exc=0., K_exc=0., Mg_ur=0., Ca_ur=0., Mg_fec=0., Ca_fec=0.,
    )
    exc.run()
    assert exc.outs[0]._COD == 0.
    assert exc.outs[1]._COD == 0.
    assert exc.outs[1].imass['P'] == 0.
    assert exc.outs[1].imass['K'] == 0.

    sed = qs.sanunits.Sedimentation(
        'SED', ins=qs.WasteStream('si', H2O=10, OtherSS=2, units='kg/hr'),
        outs=('sl', 'ss', 'sc', 'sn'),
        COD_removal=0.5, MCF_decay=0.8, max_CH4_emission=0.25,
    )
    sed.simulate()
    assert 'Total roof area' in sed.design_results
    assert sed.design_results['Total roof area'] > 0.

    sed0 = qs.sanunits.Sedimentation(
        'SED0', ins=qs.WasteStream('si0'), outs=('sl0', 'ss0', 'sc0', 'sn0'),
        COD_removal=0.5, MCF_decay=0.8, max_CH4_emission=0.25,
    )
    sed0.run()
    assert sed0.outs[1]._COD == 0.
