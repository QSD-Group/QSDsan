#!/usr/bin/env python3
# -*- coding: utf-8 -*-

'''
QSDsan: Quantitative Sustainable Design for sanitation and resource recovery systems

This module is developed by:

    Yalin Li <mailto.yalin.li@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/QSDsan/blob/main/LICENSE.txt
for license details.
'''

__all__ = (
    'test_aerobic_polishing_filter_no_negative_O2_in_outlets',
    'test_aerobic_polishing_filter_no_O2_double_count_in_air_out',
    'test_aerobic_polishing_filter_decomp_without_growth',
    'test_anaerobic_polishing_filter_no_air_injection',
    )


def _make_polishing_filter_cmps():
    '''
    Minimal QSDsan Components for PolishingFilter tests.

    Uses standard chemical IDs (CO2, O2, N2) so that get_combustion_reaction()
    and get_bmp_stoichiometry() can build balanced reaction stoichiometries.
    ``Biomass`` is a custom component not in the thermosteam database, which
    avoids the Cython-level type-slot conflict triggered by known IDs like
    ``WWTsludge``.
    '''
    import qsdsan as qs
    from qsdsan.utils import create_example_components

    ref_cmps = create_example_components()

    def _cmp(ID, particle_size, degradability, organic, **kw):
        c = qs.Component(ID, particle_size=particle_size,
                         degradability=degradability, organic=organic, **kw)
        c.copy_models_from(ref_cmps.H2O, names=('V',))
        c.default()
        return c

    AceticAcid = _cmp('AceticAcid', 'Soluble', 'Readily', True)
    CH4 = _cmp('CH4', 'Dissolved gas', 'Undegradable', False)
    CO2 = _cmp('CO2', 'Dissolved gas', 'Undegradable', False)
    H2O = _cmp('H2O', 'Soluble', 'Undegradable', False)
    O2 = _cmp('O2', 'Dissolved gas', 'Undegradable', False)
    N2 = _cmp('N2', 'Dissolved gas', 'Undegradable', False)
    # 'Biomass' is not in the thermosteam DB so Component creation works cleanly.
    Biomass = qs.Component('Biomass', phase='s', formula='CH1.8O0.5N0.2',
                            particle_size='Particulate', degradability='Slowly',
                            organic=True)
    Biomass.copy_models_from(ref_cmps.H2O, names=('V',))
    Biomass.default()

    cmps = qs.Components([AceticAcid, CH4, CO2, H2O, O2, N2, Biomass])
    cmps.compile()
    qs.set_thermo(cmps)
    return cmps


# Explicit split: solubles (except O2/N2) partially to effluent; biomass to waste.
_SPLIT = {'AceticAcid': 0.125, 'CH4': 0.15, 'CO2': 0.15, 'H2O': 0.125,
          'O2': 1.0, 'N2': 1.0, 'Biomass': 0.0}


def test_aerobic_polishing_filter_no_negative_O2_in_outlets():
    import qsdsan as qs
    qs.main_flowsheet.clear()
    _make_polishing_filter_cmps()

    # High organic load with no O2 in feed forces an O2 deficit after reactions;
    # the fix must zero out negative O2 in `inf` before split_to distributes it.
    influent = qs.WasteStream('pf_influent', AceticAcid=1, H2O=100, units='kg/hr')
    recycle = qs.WasteStream('pf_recycle')
    air = qs.WasteStream('pf_air', phase='g')
    pf = qs.sanunits.PolishingFilter(
        'PF_aerobic',
        ins=(influent, recycle, air),
        outs=('pf_biogas', 'pf_eff', 'pf_waste', 'pf_air_out'),
        filter_type='aerobic',
        biomass_ID='Biomass',
        split=_SPLIT,
        solids=('Biomass',),
    )
    pf.run()

    assert pf.outs[1].imol['O2'] >= -1e-12, (
        f"Effluent O2 is negative ({pf.outs[1].imol['O2']:.4e}): "
        "O2 deficit was not corrected before split_to"
    )
    assert pf.outs[2].imol['O2'] >= -1e-12, (
        f"Waste sludge O2 is negative ({pf.outs[2].imol['O2']:.4e}): "
        "O2 deficit was not corrected before split_to"
    )


def test_aerobic_polishing_filter_no_O2_double_count_in_air_out():
    import qsdsan as qs
    qs.main_flowsheet.clear()
    _make_polishing_filter_cmps()

    influent = qs.WasteStream('pf2_influent', AceticAcid=1, H2O=100, units='kg/hr')
    recycle = qs.WasteStream('pf2_recycle')
    air = qs.WasteStream('pf2_air', phase='g')
    pf = qs.sanunits.PolishingFilter(
        'PF_aerobic2',
        ins=(influent, recycle, air),
        outs=('pf2_biogas', 'pf2_eff', 'pf2_waste', 'pf2_air_out'),
        filter_type='aerobic',
        biomass_ID='Biomass',
        split=_SPLIT,
        solids=('Biomass',),
    )
    pf.run()

    # O2 injected via air_in was fully consumed by combustion reactions.
    # air_out should contain only N2 (inert pass-through) plus any dissolved
    # gases degassed from eff/waste — O2 must not be double-counted.
    air_in_O2 = pf.ins[2].imol['O2']
    air_out_O2 = pf.outs[3].imol['O2']
    assert air_out_O2 <= air_in_O2 + 1e-12, (
        f"air_out O2 ({air_out_O2:.4e}) exceeds air_in O2 ({air_in_O2:.4e}): "
        "consumed O2 is being double-counted in air_out"
    )


def test_aerobic_polishing_filter_decomp_without_growth():
    import qsdsan as qs

    cases = (
        ({}, True, True, 0.2028),
        ({'X_growth': 0.}, True, False, 0.26),
        ({'biodegradability': 0.5}, True, True, 0.5607),
        ({'X_decomp': 0.}, False, True, 0.78),
        ({'X_decomp': 0., 'X_growth': 0.}, False, False, 1.0),
    )
    for idx, (kwargs, expected_decomp, expected_growth, expected_aa) in enumerate(cases):
        qs.main_flowsheet.clear()
        _make_polishing_filter_cmps()
        influent = qs.WasteStream(f'pf_case_inf_{idx}', AceticAcid=1, H2O=100, units='kg/hr')
        pf = qs.sanunits.PolishingFilter(
            f'PF_case_{idx}',
            ins=(influent, qs.WasteStream(f'pf_case_rec_{idx}'),
                 qs.WasteStream(f'pf_case_air_{idx}', phase='g')),
            outs=(f'pf_case_bg_{idx}', f'pf_case_eff_{idx}',
                  f'pf_case_waste_{idx}', f'pf_case_air_out_{idx}'),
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
        assert abs(aa_out - expected_aa) <= 1e-4
        assert pf.outs[1].imol['O2'] >= -1e-12
        assert pf.outs[2].imol['O2'] >= -1e-12
        if not expected_decomp and not expected_growth:
            assert pf.i_rm is None
        else:
            assert pf.i_rm is not None
            assert len(pf.i_rm) == 1

    # Dict biodegradability selects only biodegradable non-biomass components.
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
    assert abs(aa_out - (1 - 0.74 * 0.5)) <= 1e-4

    # Zero biodegradability with X_growth=0 leaves both reaction sets empty.
    pf_zero = qs.sanunits.PolishingFilter(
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
    pf_zero.run()
    assert not pf_zero.decomp_rxns
    assert pf_zero.i_rm is None


def test_anaerobic_polishing_filter_no_air_injection():
    import qsdsan as qs
    qs.main_flowsheet.clear()
    _make_polishing_filter_cmps()

    influent = qs.WasteStream('apf_influent', AceticAcid=1, H2O=100, units='kg/hr')
    recycle = qs.WasteStream('apf_recycle')
    air = qs.WasteStream('apf_air', phase='g')
    pf = qs.sanunits.PolishingFilter(
        'PF_anaerobic',
        ins=(influent, recycle, air),
        outs=('apf_biogas', 'apf_eff', 'apf_waste', 'apf_air_out'),
        filter_type='anaerobic',
        biomass_ID='Biomass',
        split=_SPLIT,
        solids=('Biomass',),
    )
    pf.run()

    # Anaerobic filter must never inject air regardless of O2 balance.
    assert pf.ins[2].F_mol == 0, (
        "Air inlet should remain empty for anaerobic filter"
    )


if __name__ == '__main__':
    test_aerobic_polishing_filter_no_negative_O2_in_outlets()
    test_aerobic_polishing_filter_no_O2_double_count_in_air_out()
    test_aerobic_polishing_filter_decomp_without_growth()
    test_anaerobic_polishing_filter_no_air_injection()
