#!/usr/bin/env python3
# -*- coding: utf-8 -*-

'''
Regression tests for InternalCirculationRx, PolishingFilter, and
ActivatedSludgeProcess fixes.
'''

from math import ceil, pi
import pytest

from tests.test_polishing_filter import _make_polishing_filter_cmps, _SPLIT


__all__ = (
    'test_aerobic_polishing_filter_decomp_cases',
    'test_aerobic_polishing_filter_dict_and_int_biodegradability',
    'test_polishing_filter_design_cost_and_properties',
    'test_internal_circulation_rx_lumped_and_rxn_guards',
    'test_internal_circulation_rx_filter_results_and_separate_srt',
    'test_activated_sludge_process_design_and_balances',
    'test_activated_sludge_process_edge_guards',
    )


@pytest.mark.parametrize('kwargs, expected_decomp, expected_growth, expected_aa', [
    ({}, True, True, 0.2028),
    ({'X_growth': 0.}, True, False, 0.26),
    ({'biodegradability': 0.5}, True, True, 0.5607),
    ({'X_decomp': 0.}, False, True, 0.78),
    ({'X_decomp': 0., 'X_growth': 0.}, False, False, 1.0),
])
def test_aerobic_polishing_filter_decomp_cases(
    kwargs, expected_decomp, expected_growth, expected_aa,
):
    import qsdsan as qs
    qs.main_flowsheet.clear()
    _make_polishing_filter_cmps()

    influent = qs.WasteStream('pf_case_inf', AceticAcid=1, H2O=100, units='kg/hr')
    pf = qs.sanunits.PolishingFilter(
        'PF_case',
        ins=(influent, qs.WasteStream('pf_case_rec'), qs.WasteStream('pf_case_air', phase='g')),
        outs=('pf_case_biogas', 'pf_case_eff', 'pf_case_waste', 'pf_case_air_out'),
        filter_type='aerobic',
        biomass_ID='Biomass',
        split=_SPLIT,
        solids=('Biomass',),
        **kwargs,
    )
    pf.run()

    assert bool(pf.decomp_rxns) is expected_decomp
    assert bool(pf.growth_rxns) is expected_growth
    aa_out = pf.outs[1].imass['AceticAcid'] + pf.outs[2].imass['AceticAcid']
    assert aa_out == pytest.approx(expected_aa, abs=1e-4)
    assert pf.outs[1].imol['O2'] >= -1e-12
    assert pf.outs[2].imol['O2'] >= -1e-12

    if not expected_decomp and not expected_growth:
        assert pf.i_rm is None
    else:
        assert pf.i_rm is not None
        assert len(pf.i_rm) == 1


def test_aerobic_polishing_filter_dict_and_int_biodegradability():
    import qsdsan as qs
    qs.main_flowsheet.clear()
    _make_polishing_filter_cmps()

    influent = qs.WasteStream('pf_bd_inf', AceticAcid=1, CH4=0.1, H2O=100, units='kg/hr')
    pf_dict = qs.sanunits.PolishingFilter(
        'PF_dict',
        ins=(influent, qs.WasteStream('pf_bd_rec'), qs.WasteStream('pf_bd_air', phase='g')),
        outs=('pf_bd_bg', 'pf_bd_eff', 'pf_bd_waste', 'pf_bd_air_out'),
        filter_type='aerobic',
        biomass_ID='Biomass',
        X_growth=0.,
        biodegradability={'AceticAcid': 0.5, 'Biomass': 1.0, 'CH4': 1.0},
        split=_SPLIT,
        solids=('Biomass',),
    )
    pf_dict.run()

    assert pf_dict.decomp_rxns.reactants == ('AceticAcid',)
    assert not pf_dict.growth_rxns
    aa_out = pf_dict.outs[1].imass['AceticAcid'] + pf_dict.outs[2].imass['AceticAcid']
    assert aa_out == pytest.approx(1 - 0.74 * 0.5, abs=1e-4)

    pf_int = qs.sanunits.PolishingFilter(
        'PF_int',
        ins=(influent.copy('pf_int_inf'), qs.WasteStream('pf_int_rec'),
             qs.WasteStream('pf_int_air', phase='g')),
        outs=('pf_int_bg', 'pf_int_eff', 'pf_int_waste', 'pf_int_air_out'),
        filter_type='aerobic',
        biomass_ID='Biomass',
        biodegradability=1,
        split=_SPLIT,
        solids=('Biomass',),
    )
    assert isinstance(pf_int.biodegradability, float)
    assert pf_int.biodegradability == 1.0
    pf_int.biodegradability = 0
    assert pf_int.biodegradability == 0.0
    with pytest.raises(ValueError):
        pf_int.biodegradability = 1.5

    pf_zero_bd = qs.sanunits.PolishingFilter(
        'PF_zero_bd',
        ins=(influent.copy('pf_z_inf'), qs.WasteStream('pf_z_rec'),
             qs.WasteStream('pf_z_air', phase='g')),
        outs=('pf_z_bg', 'pf_z_eff', 'pf_z_waste', 'pf_z_air_out'),
        filter_type='aerobic',
        biomass_ID='Biomass',
        X_growth=0.,
        biodegradability=0,
        split=_SPLIT,
        solids=('Biomass',),
    )
    pf_zero_bd.run()
    assert not pf_zero_bd.decomp_rxns
    assert pf_zero_bd.i_rm is None


def test_polishing_filter_design_cost_and_properties():
    import qsdsan as qs
    from qsdsan.utils import auom
    qs.main_flowsheet.clear()
    _make_polishing_filter_cmps()

    ft3_to_m3 = auom('ft3').conversion_factor('m3')
    ft_to_m = auom('ft').conversion_factor('m')

    # Aerobic: T=None, solids_conc=0, high flow so multiple tanks are sized.
    empty_inf = qs.WasteStream('pf_aer_inf')
    pf_aer = qs.sanunits.PolishingFilter(
        'PF_aer_des',
        ins=(empty_inf, qs.WasteStream('pf_aer_rec'), qs.WasteStream('pf_aer_air', phase='g')),
        outs=('pf_aer_bg', 'pf_aer_eff', 'pf_aer_waste', 'pf_aer_air_out'),
        filter_type='aerobic',
        biomass_ID='Biomass',
        split=_SPLIT,
        solids=('Biomass',),
        solids_conc=0.,
        T=None,
    )
    assert pf_aer.H_ceiling == 0.95
    assert pf_aer.recir_ratio == 0.

    empty_inf.set_flow([800, 80000], 'kg/hr', ('AceticAcid', 'H2O'))
    pf_aer.simulate()
    D_aer = pf_aer.design_results
    assert pf_aer.N_filter > 2
    assert D_aer['Packing LDPE'] == pytest.approx(0.05 * D_aer['Total volume'] * ft3_to_m3)
    assert D_aer['Packing HDPE'] == pytest.approx(D_aer['Packing LDPE'])
    assert pf_aer.d <= pf_aer.d_max / ft_to_m + 1e-9
    expected_D_aer = (D_aer['Total volume'] / pf_aer.N_filter) / (pi / 4 * pf_aer.d**2)
    assert pf_aer.D == pytest.approx(expected_D_aer)
    assert pf_aer.heat_exchanger.outs[0].T == pytest.approx(empty_inf.T)
    assert pf_aer.lift_pump.ID == f'{pf_aer.ID}_lift'

    # Anaerobic: include degassing membrane and verify design units.
    an_inf = qs.WasteStream('pf_an_inf', AceticAcid=20, H2O=2000, units='kg/hr')
    pf_an = qs.sanunits.PolishingFilter(
        'PF_an_des',
        ins=(an_inf, qs.WasteStream('pf_an_rec'), qs.WasteStream('pf_an_air', phase='g')),
        outs=('pf_an_bg', 'pf_an_eff', 'pf_an_waste', 'pf_an_air_out'),
        filter_type='anaerobic',
        biomass_ID='Biomass',
        split=_SPLIT,
        solids=('Biomass',),
        include_degassing_membrane=True,
        T=30 + 273.15,
    )
    pf_an.simulate()
    D_an = pf_an.design_results
    assert pf_an.N_degasser == ceil(pf_an.Q_cmd / 30)
    expected_D_an = (D_an['Total volume'] / pf_an.N_filter) / (pi / 4 * pf_an.d**2)
    assert pf_an.D == pytest.approx(expected_D_an)
    assert pf_an.heat_exchanger.outs[0].T == pytest.approx(30 + 273.15)


def test_internal_circulation_rx_lumped_and_rxn_guards():
    import qsdsan as qs
    qs.main_flowsheet.clear()
    _make_polishing_filter_cmps()

    inf = qs.WasteStream('ic_inf', AceticAcid=5, Biomass=0.2, H2O=100, units='kg/hr')
    ic = qs.sanunits.InternalCirculationRx(
        'IC1',
        ins=inf,
        outs=('ic_gas', 'ic_eff', 'ic_waste'),
        method='lumped',
        biomass_ID='Biomass',
        vessel_type='Conventional',
        biodegradability=1,
        T=None,
    )
    assert ic.vessel_type == 'Conventional'
    assert isinstance(ic.biodegradability['AceticAcid'], float)
    ic.simulate()
    assert ic.Xi == pytest.approx(inf.imass['Biomass'] / inf.F_vol)
    assert ic.Xe == pytest.approx(ic.outs[1].imass['Biomass'] / ic.outs[1].F_vol)
    assert ic.Xw == pytest.approx(ic.outs[2].imass['Biomass'] / ic.outs[2].F_vol)
    expected_srt = ic.Xe * ic.Vliq / (ic.Qw * ic.Xw + ic.Qe * ic.Xe)
    assert ic.SRT == pytest.approx(expected_srt)
    assert ic.heat_exchanger.outs[0].T == pytest.approx(inf.T)

    # Dict biodegradability defaults omitted components to 0.
    ic.biodegradability = {'AceticAcid': 0.8}
    assert ic.biodegradability['AceticAcid'] == 0.8
    assert ic.biodegradability['CH4'] == 0.0

    # Zero-yield reaction refresh branches and T assignment.
    ic.T = 35 + 273.15
    ic._refresh_rxns(Y_biogas=0., Y_biomass=0.05)
    assert not ic.biogas_rxns
    assert ic.growth_rxns
    assert ic.i_rm is not None
    ic._run()
    assert ic.outs[1].T == pytest.approx(35 + 273.15)

    ic._refresh_rxns(Y_biogas=0.86, Y_biomass=0.)
    assert ic.biogas_rxns
    assert not ic.growth_rxns
    assert ic.i_rm is not None
    ic._run()

    ic._refresh_rxns(Y_biogas=0., Y_biomass=0.)
    assert not ic.biogas_rxns
    assert not ic.growth_rxns
    assert ic.i_rm is None
    ic._run()

    # Zero-biomass SRT returns 0 rather than raising ZeroDivisionError.
    zero_bio_inf = qs.WasteStream('ic_zb_inf', AceticAcid=5, H2O=100, units='kg/hr')
    ic_zb = qs.sanunits.InternalCirculationRx(
        'IC_zb',
        ins=zero_bio_inf,
        outs=('ic_zb_gas', 'ic_zb_eff', 'ic_zb_waste'),
        method='lumped',
        biomass_ID='Biomass',
        Y_biomass=0.,
        Y_biogas=0.86,
    )
    ic_zb._run()
    assert ic_zb.SRT == 0.


def test_internal_circulation_rx_filter_results_and_separate_srt():
    from biosteam.exceptions import DesignError
    import qsdsan as qs
    from qsdsan.unit_operations.static import InternalCirculationRx

    params = (10., 9., 5., 1., 100.)
    # Non-positive Vb / Vt candidates must be skipped.
    with pytest.raises(DesignError):
        InternalCirculationRx._filter_results(
            'separate', params, [(10., 1., 2., 0.), (10., 1., 2., 100.)],
        )

    # Single feasible solution returned directly.
    only = (10., 1.2, 2., 50.)
    assert InternalCirculationRx._filter_results('separate', params, [only]) == only

    # Multiple feasible solutions choose the lowest effluent biomass (Xe).
    sol_hi_xe = (8., 2.0, 2., 50.)
    sol_lo_xe = (12., 0.8, 2., 50.)
    assert InternalCirculationRx._filter_results(
        'separate', params, [sol_hi_xe, sol_lo_xe],
    ) == sol_lo_xe

    # Separate-mode SRT property uses Qw/Xw/Fxt/Qe/Xe/Vb/Vt and handles zero denom.
    qs.main_flowsheet.clear()
    _make_polishing_filter_cmps()
    inf = qs.WasteStream('ic_sep_inf', AceticAcid=5, Biomass=0.2, H2O=100, units='kg/hr')
    ic_sep = qs.sanunits.InternalCirculationRx(
        'IC_sep',
        ins=inf,
        outs=('ic_sep_gas', 'ic_sep_eff', 'ic_sep_waste'),
        method='separate',
        biomass_ID='Biomass',
    )
    ic_sep._Vb, ic_sep._Vt = 40., 60.
    ic_sep.outs[1].set_flow([0.1, 99], 'kg/hr', ('Biomass', 'H2O'))
    ic_sep.outs[2].set_flow([0.5, 1], 'kg/hr', ('Biomass', 'H2O'))
    denom = ic_sep.Qw * ic_sep.Xw + ic_sep.Fxt * ic_sep.Qe * ic_sep.Xe
    expected_srt = (ic_sep.Xw * ic_sep.Vb + ic_sep.Xe * ic_sep.Vt) / denom
    assert ic_sep.SRT == pytest.approx(expected_srt)

    ic_sep.outs[1].empty()
    ic_sep.outs[2].empty()
    ic_sep.outs[1].set_flow([99], 'kg/hr', ('H2O',))
    ic_sep.outs[2].set_flow([1], 'kg/hr', ('H2O',))
    assert ic_sep.SRT == 0.


def test_activated_sludge_process_design_and_balances():
    import qsdsan as qs
    from qsdsan.utils import auom, create_example_wwt_components
    qs.main_flowsheet.clear()
    create_example_wwt_components()

    inf = qs.WasteStream('asp_inf')
    inf.set_flow_by_concentration(
        flow_tot=20,
        concentrations={'Substrate': 300, 'X': 50, 'X_inert': 100, 'CO2': 10},
        units=('mgd', 'mg/L'),
    )
    asp = qs.sanunits.ActivatedSludgeProcess(
        'ASP1',
        ins=(inf, 'asp_air'),
        outs=('asp_eff', 'asp_was', 'asp_offgas'),
    )
    asp.simulate()

    assert asp.SRT == asp._SRT
    assert asp.R == pytest.approx(
        asp.X_v * (1 - asp.HRT / asp.SRT) / (asp.X_w - asp.X_v)
    )
    assert asp.L_tank <= auom('m').convert(30, 'ft') + 1e-9
    expected_area = auom('g').convert((asp.Q + asp.Q_ras) * asp.X_v, 'lb') / asp.SLR / asp.N_train
    assert asp.A_clarifier == pytest.approx(expected_area)
    air_cfm = auom('m3/hr').convert(asp.ins[1].F_vol, 'cfm')
    assert asp.blower.gas_demand_per_reactor == pytest.approx(air_cfm / asp.N_train)
    assert asp.ins[1].imol['N2'] == pytest.approx(asp.ins[1].imol['O2'] / 0.21 * 0.79)
    assert asp.outs[2].imol['N2'] == pytest.approx(asp.ins[1].imol['N2'])
    assert asp.inf_pump.ID == f'{asp.ID}_inf'
    assert asp.recir_pump.ID == f'{asp.ID}_recir'
    assert asp.outs[0].iconc['CO2'] == pytest.approx(10, rel=1e-2)


def test_activated_sludge_process_edge_guards():
    import qsdsan as qs
    from qsdsan.utils import create_example_wwt_components
    qs.main_flowsheet.clear()
    create_example_wwt_components()

    # Non-positive net growth rate raises ValueError.
    inf = qs.WasteStream('asp_edge_inf')
    inf.set_flow_by_concentration(
        flow_tot=1,
        concentrations={'Substrate': 300, 'X': 50, 'X_inert': 100},
        units=('mgd', 'mg/L'),
    )
    asp_bad_growth = qs.sanunits.ActivatedSludgeProcess(
        'ASP_bg',
        ins=(inf, 'asp_bg_air'),
        outs=('asp_bg_eff', 'asp_bg_was', 'asp_bg_offgas'),
        Y=0.1, q_hat=2., b=0.5,
    )
    with pytest.raises(ValueError, match='Net biomass growth rate'):
        asp_bad_growth._run()

    # Rounded SRT <= SRT_min raises ValueError.
    asp_bad_srt = qs.sanunits.ActivatedSludgeProcess(
        'ASP_bs',
        ins=(inf.copy('asp_bs_inf'), 'asp_bs_air'),
        outs=('asp_bs_eff', 'asp_bs_was', 'asp_bs_offgas'),
        Y=0.5, q_hat=2., b=0.6, SF=1.0,
    )
    with pytest.raises(ValueError, match='exceed `SRT_min`'):
        asp_bad_srt._run()

    # Explicit X_i0=0. and zero influent substrate (S_0=0) avoid ZeroDivisionError.
    inf_zero = qs.WasteStream('asp_z_inf')
    inf_zero.set_flow_by_concentration(
        flow_tot=1,
        concentrations={'H2O': 1e6},
        units=('mgd', 'mg/L'),
    )
    asp_zero = qs.sanunits.ActivatedSludgeProcess(
        'ASP_z',
        ins=(inf_zero, 'asp_z_air'),
        outs=('asp_z_eff', 'asp_z_was', 'asp_z_offgas'),
        X_i0=0.,
    )
    asp_zero._run()
    assert asp_zero.outs[0].iconc['Substrate'] == 0.

    # When Q_was == 0, RAS stream is emptied instead of dividing by zero.
    asp_qwas0 = qs.sanunits.ActivatedSludgeProcess(
        'ASP_qw0',
        ins=(inf.copy('asp_qw0_inf'), 'asp_qw0_air'),
        outs=('asp_qw0_eff', 'asp_qw0_was', 'asp_qw0_offgas'),
        X_i0=0.,
    )
    from qsdsan.utils import auom
    Q_Ld = auom('m3/hr').convert(asp_qwas0.ins[0].F_vol, 'L/d')
    net_growth = asp_qwas0.Y * asp_qwas0.q_hat - asp_qwas0.b
    srt = round(asp_qwas0.SF / net_growth)
    S = asp_qwas0.K * ((1 + asp_qwas0.b * srt) / (srt * net_growth - 1))
    S_0 = asp_qwas0.ins[0].COD
    hrt = srt / asp_qwas0.X_v * (
        asp_qwas0.Y * (S_0 - S) * (1 + (1 - asp_qwas0.f_d) * asp_qwas0.b * srt)
        / (1 + asp_qwas0.b * srt)
    )
    dX_vdt = asp_qwas0.X_v * (Q_Ld * hrt) / srt
    asp_qwas0.X_e = dX_vdt / Q_Ld
    asp_qwas0._run()
    assert asp_qwas0.Q_was == 0.
    assert asp_qwas0._ras.F_mass == 0.

    # Zero influent flow in _design_pump sets recycle pump capacity_factor to 0.
    asp_empty_pump = qs.sanunits.ActivatedSludgeProcess(
        'ASP_ep',
        ins=(qs.WasteStream('asp_ep_inf'), 'asp_ep_air'),
        outs=('asp_ep_eff', 'asp_ep_was', 'asp_ep_offgas'),
    )
    asp_empty_pump.N_train = 2
    asp_empty_pump._design_pump()
    assert asp_empty_pump.recir_pump.capacity_factor == 0.
