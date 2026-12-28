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


def test_biogenic_refinery_carbonizer_base_temp_and_npk():
    import qsdsan as qs
    qs.main_flowsheet.clear()
    _make_sanitation_cmps()
    qs.ImpactItem.get_item('ElectricMotor').functional_unit = 'ea'

    waste = qs.WasteStream('br_waste', H2O=10, C=5, N=2, K=0.5, OtherSS=20, units='kg/hr')
    waste.imass['P'] = 1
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
    sw0 = qs.WasteStream('sw0', H2O=10, NH3=1, units='kg/hr')
    sw0.imass['P'] = 1
    bad = qs.sanunits.BiogenicRefineryStruvitePrecipitation(
        'STR_BAD',
        ins=(sw0, 'mh0', 'mc0', 'bf0'),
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

