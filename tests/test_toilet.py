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


def test_excretion_zero_urine_fraction_preserves_npk():
    import qsdsan as qs
    qs.main_flowsheet.clear()
    _make_sanitation_cmps()

    ref = qs.sanunits.Excretion(
        'EXC_REF', outs=('ur_ref', 'fec_ref'),
        N_ur=0.5, P_ur=0.5, K_ur=0.5,
    )
    ref.run()
    tot_N_ref = (ref.outs[0].imass['NH3'] + ref.outs[0].imass['NonNH3']
                 + ref.outs[1].imass['NH3'] + ref.outs[1].imass['NonNH3'])
    tot_P_ref = ref.outs[0].imass['P'] + ref.outs[1].imass['P']
    tot_K_ref = ref.outs[0].imass['K'] + ref.outs[1].imass['K']
    assert tot_N_ref > 0. and tot_P_ref > 0. and tot_K_ref > 0.

    exc0 = qs.sanunits.Excretion(
        'EXC_Z', outs=('ur_z', 'fec_z'),
        N_ur=0., P_ur=0., K_ur=0.,
    )
    exc0.run()
    assert exc0.outs[0].imass['NH3'] + exc0.outs[0].imass['NonNH3'] == 0.
    assert exc0.outs[0].imass['P'] == 0.
    assert exc0.outs[0].imass['K'] == 0.
    assert exc0.outs[1].imass['NH3'] + exc0.outs[1].imass['NonNH3'] == pytest.approx(tot_N_ref)
    assert exc0.outs[1].imass['P'] == pytest.approx(tot_P_ref)
    assert exc0.outs[1].imass['K'] == pytest.approx(tot_K_ref)
