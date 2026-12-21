#!/usr/bin/env python3
# -*- coding: utf-8 -*-

'''
QSDsan: Quantitative Sustainable Design for sanitation and resource recovery systems

This module is developed by:

    Joy Zhang <joycheung1994@gmail.com>

    Yalin Li <mailto.yalin.li@gmail.com>

    Yoel Cortes-Pena <yoelcortes@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/QSDsan/blob/main/LICENSE.txt
for license details.
'''

__all__ = ('test_dyn_sys', 'test_dynamic_influent_noncyclic',
           'test_dynamic_zero_flow_stream', 'test_flat_bottom_clarifier_ode_flow_balance')

def test_dyn_sys():
    from qsdsan import process_models as pc, unit_operations as su, set_thermo, System
    import numpy as np
    from numpy.testing import assert_allclose

    cmps = pc.create_asm1_cmps()
    DI = su.DynamicInfluent('Dyn_Inf')
    S1 = su.Splitter('Split', ins=DI-0, split=0.3, init_with='WasteStream')
    M1 = su.Mixer('Mix', ins=(S1-0, S1-1), outs=('Dyn_Eff'))
    sys = System('test_sys', path=(DI, S1, M1))
    sys.set_dynamic_tracker(DI.outs[0], M1.outs[0])

    t = 1
    t_step = 0.05
    sys.simulate(t_span=(0,t),
                 t_eval=np.arange(0, t+t_step, t_step))
    dinf = sys.units[0].outs[0]
    deff = sys.units[-1].outs[0]
    assert_allclose(deff.scope.record, dinf.scope.record, rtol=1e-12)


def test_dynamic_influent_noncyclic(tmp_path):
    """Non-cyclic input (first and last rows differ) used to enter a branch that
    called ``df.append`` -- a silent no-op on pre-pandas-2.0 and an AttributeError
    on pandas >=2.0. The fix uses ``pd.concat`` and re-assigns ``self._data``;
    the phantom final point should now actually be appended.
    """
    import numpy as np
    import pandas as pd
    from qsdsan import process_models as pc, unit_operations as su, set_thermo, System

    set_thermo(pc.create_asm1_cmps())
    p = tmp_path / 'noncyclic.csv'
    t = np.linspace(0, 10, 21)
    pd.DataFrame({'t': t,
                  'S_S': np.where(t < 4.0, 50.0, 300.0),
                  'Q': 1000.0}).to_csv(p, index=False)
    DI = su.DynamicInfluent('DI_nc', data_file=str(p))
    # Phantom point appended: _data has +1 row, t_end extrapolated past 10.
    assert len(DI._data) == 22
    assert DI._t_end > 10.0
    # Construction is still functional end-to-end.
    sys = System('s_nc', path=(DI,))
    sys.set_dynamic_tracker(DI.outs[0])
    sys.simulate(t_span=(0, 10), t_eval=np.linspace(0, 10, 11))


def test_dynamic_zero_flow_stream():
    '''A stream with exactly zero flow (here, the second outlet of a splitter with all
    flow to the first) used to fail when writing the dynamic state back to the stream
    (``RuntimeError: <WasteStream> is empty``), after the simulation had finished.
    '''
    from qsdsan import process_models as pc, unit_operations as su, System

    pc.create_asm1_cmps()
    DI = su.DynamicInfluent('Dyn_Inf_zero')
    S1 = su.Splitter('Split_zero', ins=DI-0, split=1.0, init_with='WasteStream')
    M1 = su.Mixer('Mix_zero', ins=(S1-0, S1-1), outs='Dyn_Eff_zero')
    sys = System('zero_flow_sys', path=(DI, S1, M1))
    sys.simulate(t_span=(0, 0.5), method='RK23')
    assert S1.outs[1].isempty()
    assert S1.outs[0].F_vol > 0


def test_flat_bottom_clarifier_ode_flow_balance():
    '''Verify dynamic flow and ODE TSS balance when sludge withdrawal exceeds influent flow.'''
    import numpy as np
    from numpy.testing import assert_allclose
    from qsdsan import WasteStream, process_models as pc, set_thermo
    from qsdsan.unit_operations import FlatBottomCircularClarifier

    cmps = pc.create_asm1_cmps()
    set_thermo(cmps)

    ws = WasteStream('inf_fb', S_S=50, X_BH=2000, H2O=100000, units='kg/d')
    ws.set_total_flow(100.0, 'm3/d')
    c = FlatBottomCircularClarifier(
        ID='fb_over', ins=ws, outs=('eff_fb', 'ras_fb', 'was_fb'),
        underflow=80.0, wastage=40.0,
    )
    ws.state = np.append(ws.conc, 100.0)
    c._ins_QC = np.array([ws.state.copy()])
    c._init_state()
    c._update_state()
    eff, ras, was = c.outs
    assert_allclose(eff.state[-1], 0.0, atol=1e-12)
    assert_allclose(ras.state[-1], 100.0 * 80.0 / 120.0, rtol=1e-12)
    assert_allclose(was.state[-1], 100.0 * 40.0 / 120.0, rtol=1e-12)
    assert_allclose(eff.state[-1] + ras.state[-1] + was.state[-1], 100.0, rtol=1e-12)

    c._compile_ODE()
    c._ODE(0.0, c._ins_QC, c._state, np.zeros_like(c._ins_QC))
    n = c._N_layer
    X_in = sum(ws.state[:-1] * cmps.i_mass * cmps.x)
    dM_dt = c._dstate[-n:].sum() * c._A * c._hj
    assert_allclose(dM_dt, 100.0 * X_in - 100.0 * c._state[-1], rtol=1e-9, atol=1e-9)

    ws_empty = WasteStream('inf_fb0')
    c0 = FlatBottomCircularClarifier(
        ID='fb_zero', ins=ws_empty, outs=('eff_fb0', 'ras_fb0', 'was_fb0'),
        underflow=80.0, wastage=40.0,
    )
    ws_empty.state = np.zeros(len(cmps) + 1)
    c0._ins_QC = np.array([ws_empty.state.copy()])
    c0._init_state()
    c0._update_state()
    assert all(o.state[-1] == 0.0 for o in c0.outs)
    c0._compile_ODE()
    c0._ODE(0.0, c0._ins_QC, c0._state, np.zeros_like(c0._ins_QC))
    assert np.all(np.isfinite(c0._dstate))


if __name__ == '__main__':
    test_dyn_sys()
    test_dynamic_zero_flow_stream()
    test_flat_bottom_clarifier_ode_flow_balance()