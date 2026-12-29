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
    assert conc.outs[0].imass['NH3'] == pytest.approx(
        tot_nh3_in * (1 - conc.drying_NH3_emissions) - conc.outs[1].imass['NH3']
    )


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


def test_g2rt_concentrator_excess_water_mass_balance():
    import qsdsan as qs
    qs.main_flowsheet.clear()
    _make_sanitation_cmps()

    # mSCWOConcentratorModule: solubles sent to excess_water are subtracted from waste_out
    # so P, K, NH3, NonNH3, and sCOD conserve mass at excess_water_recirculate_ratio=1.
    ro_w = qs.WasteStream('m_ro', H2O=10, sCOD=1.0, NH3=0.4, NonNH3=0.2, K=0.3, OtherSS=1.0, units='kg/hr')
    ro_w.imass['P'] = 0.2
    liq = qs.WasteStream('m_liq', H2O=15, sCOD=0.5, NH3=0.6, NonNH3=0.1, K=0.2, units='kg/hr')
    liq.imass['P'] = 0.1
    ash = qs.WasteStream('m_ash', H2O=1, xCOD=0.5, OtherSS=2.0, K=0.1, phase='s', units='kg/hr')
    ash.imass['P'] = 0.05

    conc = qs.sanunits.mSCWOConcentratorModule(
        'MCONC_MB',
        ins=(ro_w, liq, ash),
        outs=('mc_out', 'mc_exc', 'mc_n2o', 'mc_ch4', 'mc_nh3', 'mc_vap'),
        excess_water_recirculate_ratio=1.0,
    )
    conc.run()
    w_out, exc, _, ch4, _, vap = conc.outs

    tot_p_in = sum(s.imass['P'] for s in conc.ins)
    tot_k_in = sum(s.imass['K'] for s in conc.ins)
    tot_nh3_in = sum(s.imass['NH3'] for s in conc.ins)
    tot_nonnh3_in = sum(s.imass['NonNH3'] for s in conc.ins)
    tot_scod_in = sum(s.imass['sCOD'] for s in conc.ins)
    tot_h2o_in = sum(s.imass['H2O'] for s in conc.ins)

    assert exc.imass['P'] > 0.
    assert w_out.imass['P'] + vap.imass['P'] + exc.imass['P'] == pytest.approx(tot_p_in)
    assert w_out.imass['K'] + vap.imass['K'] + exc.imass['K'] == pytest.approx(tot_k_in)
    assert w_out.imass['NonNH3'] + exc.imass['NonNH3'] == pytest.approx(tot_nonnh3_in)
    assert w_out.imass['H2O'] + exc.imass['H2O'] + vap.imass['H2O'] == pytest.approx(tot_h2o_in)
    # NH3 mass balance: waste_out + excess_water + drying_NH3_to_air == tot_NH3_in
    drying_nh3 = conc.drying_NH3_emissions * tot_nh3_in
    assert w_out.imass['NH3'] + exc.imass['NH3'] + drying_nh3 == pytest.approx(tot_nh3_in)
    # sCOD is not double-subtracted when excess_water is removed via solubles.
    cod_emitted = (conc.drying_CO2_to_air / 44 * 12 + ch4.imass['CH4'] / 16 * 12) / conc.carbon_COD_ratio
    assert w_out.imass['sCOD'] + exc.imass['sCOD'] + cod_emitted == pytest.approx(tot_scod_in)

    # Extreme uncertainty draw (drying_NH3_emissions + excess_water_recirculation > 1):
    # excess_water NH3 is capped at remaining waste_out NH3 so mass stays non-negative and conserved.
    conc_hi = qs.sanunits.mSCWOConcentratorModule(
        'MCONC_HI',
        ins=(ro_w.copy('m_ro2'), liq.copy('m_liq2'), ash.copy('m_ash2')),
        outs=('mch_out', 'mch_exc', 'mch_n2o', 'mch_ch4', 'mch_nh3', 'mch_vap'),
        excess_water_recirculate_ratio=1.0,
        drying_NH3_emissions=0.83,
        excess_water_recirculation=0.4,
    )
    conc_hi.run()
    assert conc_hi.outs[0].imass['NH3'] == pytest.approx(0.)
    assert conc_hi.outs[1].imass['NH3'] == pytest.approx(tot_nh3_in * (1 - 0.83))
    assert conc_hi.outs[0].imass['P'] + conc_hi.outs[5].imass['P'] + conc_hi.outs[1].imass['P'] == pytest.approx(tot_p_in)

    # VRConcentrator: identical soluble mass balance and non-negativity guarantees.
    v_in = qs.WasteStream('vr_mb_in', H2O=20, OtherSS=2, sCOD=1.5, NH3=0.5, NonNH3=0.3, K=0.2, units='kg/hr')
    v_in.imass['P'] = 0.15
    vrc = qs.sanunits.VRConcentrator(
        'VRCONC_MB',
        ins=v_in,
        outs=('v_out', 'v_exc', 'v_n2o', 'v_ch4', 'v_nh3', 'v_vap'),
        excess_water_recirculate_ratio=1.0,
    )
    vrc.run()
    vo, ve, _, vch4, _, vvap = vrc.outs
    assert ve.imass['P'] > 0.
    assert vo.imass['P'] + vvap.imass['P'] + ve.imass['P'] == pytest.approx(v_in.imass['P'])
    assert vo.imass['K'] + vvap.imass['K'] + ve.imass['K'] == pytest.approx(v_in.imass['K'])
    assert vo.imass['NonNH3'] + ve.imass['NonNH3'] == pytest.approx(v_in.imass['NonNH3'])
    assert vo.imass['H2O'] + ve.imass['H2O'] + vvap.imass['H2O'] == pytest.approx(v_in.imass['H2O'])
    v_dry_nh3 = vrc.drying_NH3_emissions * v_in.imass['NH3']
    assert vo.imass['NH3'] + ve.imass['NH3'] + v_dry_nh3 == pytest.approx(v_in.imass['NH3'])
    v_cod_em = (vrc.drying_CO2_to_air / 44 * 12 + vch4.imass['CH4'] / 16 * 12) / vrc.carbon_COD_ratio
    assert vo.imass['sCOD'] + ve.imass['sCOD'] + v_cod_em == pytest.approx(v_in.imass['sCOD'])

    # VRConcentrator at ratio=0 produces zero excess_water and preserves P/K/NH3 balance.
    vrc0 = qs.sanunits.VRConcentrator(
        'VRCONC_R0',
        ins=v_in.copy('vr_r0_in'),
        outs=('v0_out', 'v0_exc', 'v0_n2o', 'v0_ch4', 'v0_nh3', 'v0_vap'),
        excess_water_recirculate_ratio=0.0,
    )
    vrc0.run()
    assert vrc0.outs[1].F_mass == pytest.approx(0.)
    assert vrc0.outs[0].imass['P'] + vrc0.outs[5].imass['P'] == pytest.approx(v_in.imass['P'])

    # VRConcentrator extreme draw cap check.
    vrc_hi = qs.sanunits.VRConcentrator(
        'VRCONC_HI',
        ins=v_in.copy('vr_hi_in'),
        outs=('vh_out', 'vh_exc', 'vh_n2o', 'vh_ch4', 'vh_nh3', 'vh_vap'),
        excess_water_recirculate_ratio=1.0,
        drying_NH3_emissions=0.83,
        excess_water_recirculation=0.4,
    )
    vrc_hi.run()
    assert vrc_hi.outs[0].imass['NH3'] == pytest.approx(0.)
    assert vrc_hi.outs[1].imass['NH3'] == pytest.approx(v_in.imass['NH3'] * (1 - 0.83))


def test_g2rt_combustor_wood_pellet_co2_stoichiometry():
    import qsdsan as qs
    qs.main_flowsheet.clear()
    cmps = _make_sanitation_cmps()

    cakes = qs.WasteStream(
        'vrc_c', H2O=2, sCOD=1, xCOD=3, NH3=0.5, NonNH3=0.5,
        K=0.2, OtherSS=5, units='kg/hr',
    )
    cakes.imass['P'] = 0.2
    comb = qs.sanunits.VolumeReductionCombustor(
        'VRC_CO2',
        ins=(cakes, 'pellets_co2', 'air_co2'),
        outs=('ash_c', 'gas_c', 'ch4_c', 'n2o_c', 'no_c', 'so2_c', 'nh3_c'),
    )
    comb.run()
    wood_pellets = comb.ins[1]
    air = comb.ins[2]
    gas = comb.outs[1]

    expected_pellet_co2 = cmps['WoodPellet']._i_C * wood_pellets.imass['WoodPellet'] / 12 * 44
    assert expected_pellet_co2 > 0.
    assert gas.imass['CO2'] == pytest.approx(comb.CO2_from_solids + expected_pellet_co2)
    # 1 mol O2 (32 g) per 1 mol CO2 (44 g)
    assert air.imass['O2'] == pytest.approx(gas.imass['CO2'] / 44 * 32)

    # Zero-COD solids isolate pellet-only CO2 conversion.
    inert_cakes = qs.WasteStream('vrc_inert', H2O=1, OtherSS=4, units='kg/hr')
    comb_inert = qs.sanunits.VolumeReductionCombustor(
        'VRC_INERT',
        ins=(inert_cakes, 'pellets_inert', 'air_inert'),
        outs=('ash_i', 'gas_i', 'ch4_i', 'n2o_i', 'no_i', 'so2_i', 'nh3_i'),
    )
    comb_inert.run()
    assert comb_inert.CO2_from_solids == pytest.approx(0.)
    assert comb_inert.outs[1].imass['CO2'] == pytest.approx(
        cmps['WoodPellet']._i_C * comb_inert.ins[1].imass['WoodPellet'] * 44 / 12
    )
