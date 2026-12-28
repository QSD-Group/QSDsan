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
        K=0.3, OtherSS=1.0, units='kg/hr',
    )
    feces.imass['P'] = 0.2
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

    ro_waste = qs.WasteStream('ro_w', H2O=5, sCOD=0.5, NH3=0.2, K=0.05, units='kg/hr')
    ro_waste.imass['P'] = 0.05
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
        K=0.2, OtherSS=5, units='kg/hr',
    )
    cakes.imass['P'] = 0.2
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
    ro_perm = qs.WasteStream('ro_perm', H2O=1000, sCOD=0.5, units='kg/hr')
    fwm = qs.sanunits.FWMixer('FWM', ins=('tap', ro_perm), outs='flush', N_tot_user=6)
    with pytest.warns(RuntimeWarning, match='exceeds flushing demand'):
        fwm.run()
    assert fwm.ins[0].imass['H2O'] == 0.
    assert fwm.outs[0].imass['H2O'] == pytest.approx(1000.)
    assert fwm.outs[0].imass['sCOD'] == pytest.approx(0.5)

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
    vrc_in = qs.WasteStream('vrc_in', H2O=20, OtherSS=2, sCOD=1, NH3=0.5, K=0.1, units='kg/hr')
    vrc_in.imass['P'] = 0.1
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



def test_mscwo_gas_module_init_with():
    import qsdsan as qs
    qs.main_flowsheet.clear()
    _make_sanitation_cmps()

    gas_ws = qs.sanunits.mSCWOGasModule('G_WS', ins='air_ws_in', outs='air_ws_out')
    assert isinstance(gas_ws.ins[0], qs.WasteStream)
    assert isinstance(gas_ws.outs[0], qs.WasteStream)

    gas_s = qs.sanunits.mSCWOGasModule('G_S', ins='air_s_in', outs='air_s_out', init_with='Stream')
    assert type(gas_s.ins[0]) is qs.Stream
    assert type(gas_s.outs[0]) is qs.Stream

    existing_in = qs.Stream('air_existing', N2=0.79, O2=0.21, phase='g', units='kg/hr')
    gas_mix = qs.sanunits.mSCWOGasModule('G_MIX', ins=existing_in, outs='air_mix_out', init_with='WasteStream')
    assert type(gas_mix.ins[0]) is qs.Stream
    assert isinstance(gas_mix.outs[0], qs.WasteStream)
