"""Spatial attachment-cohort regression and real phase feedback smoke test."""
import json
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from unittest.mock import patch
import ufl
from dolfinx import fem
from conservative_occupancy import conservative_occupancy
from thermoelastic_solver import axisymmetric_strain
from model_config import smoke_config
from static_coupling import build_static_mechanics
from thermoelastic_solver import ReferenceGeometry,cu_at_250C,sio2_dielectric
from plasticity import BilinearPlasticity
from cohort_mechanics import CohortMechanics
from feedback_coupling import MechanicalFeedback
from phase_field_solver import run_phase_field


def main():
    config=replace(smoke_config(),mechanics_nr=8,mechanics_nz=8,dt_s=.025,max_dt_s=.025,write_fields=True)
    static=build_static_mechanics(config);initial=static.native_result;g=ReferenceGeometry()
    def engine(reference='stress_free_at_attachment',cap=8):
        return CohortMechanics(initial.u_dimless_field.function_space.mesh,g,
            replace(cu_at_250C(),T_ref_K=config.reference_C+273.15),
            replace(sio2_dielectric(),T_ref_K=config.reference_C+273.15),
            config.temperature_C+273.15,BilinearPlasticity(),initial,
            attachment_reference=reference,max_cohorts=cap)
    r=np.linspace(0,.5,41)
    def propose(e,shift=0):return e.propose(r,g.cu_top-e.mapping.base_z+e.mapping.shift(r)+shift)
    checkpoint=initial.plastic_state.snapshot()
    e=engine();same=propose(e)
    np.testing.assert_allclose(same.result.u_dimless_field.x.array,initial.u_dimless_field.x.array,atol=1e-9,rtol=1e-6)
    np.testing.assert_allclose(same.result.W_field.x.array,initial.W_field.x.array,atol=.1,rtol=1e-5)
    # Splitting identical cohorts cannot change equilibrium or stored energy.
    split=engine();a=split.groups[0].copy();b=split.groups[0].copy()
    a.weight.x.array[:]*=.3;b.weight.x.array[:]*=.7;split.groups=(a,b)
    divided=propose(split)
    np.testing.assert_allclose(divided.result.u_dimless_field.x.array,same.result.u_dimless_field.x.array,atol=1e-10,rtol=1e-7)
    np.testing.assert_allclose(divided.result.W_field.x.array,same.result.W_field.x.array,atol=.01,rtol=1e-6)
    fraction,_=conservative_occupancy(e.mesh,g,r,np.full_like(r,g.cu_top+.003))
    prepared=e.prepare(fraction);new=prepared[-1]
    Q=new.state.strain.function_space
    elastic=fem.Function(Q)
    expr=axisymmetric_strain(e.result.u_dimless_field,ufl.SpatialCoordinate(e.mesh)[0])-e.cu.alpha_1_K*(e.temperature-e.cu.T_ref_K)*ufl.Identity(3)-new.offset
    elastic.interpolate(fem.Expression(expr,Q.element.interpolation_points))
    np.testing.assert_allclose(elastic.x.array,0,atol=1e-14)
    # Solver failure must not alter accepted histories, weights, or displacement.
    before=[(group.weight.x.array.copy(),group.offset.x.array.copy(),group.state.snapshot()) for group in e.groups]
    with patch('cohort_plasticity.NonlinearProblem.solve',side_effect=RuntimeError('injected equilibrium failure')):
        try:propose(e,.003)
        except RuntimeError:pass
        else:raise AssertionError('Injected failure not propagated')
    for group,(weight,offset,state) in zip(e.groups,before):
        np.testing.assert_array_equal(group.weight.x.array,weight)
        np.testing.assert_array_equal(group.offset.x.array,offset)
        for a,b in zip(group.state.snapshot(),state):np.testing.assert_array_equal(a,b)
    assert e.version==0
    born=propose(e,.003);original=propose(engine('original'),.003)
    assert len(born.result.cohorts)>=2
    delta=float(np.max(np.abs(born.result.u_dimless_field.x.array-original.result.u_dimless_field.x.array))*g.L0_nm)
    assert delta>1e-6
    assert e.version==0
    assert born.result.stats["plastic_load_history"][-1]["max_yield_violation_Pa"]<1.
    e.commit(born)
    reduced=fem.Function(e.occupancy.function_space)
    reduced.x.array[:]=.7*e.occupancy.x.array
    retained=e.prepare(reduced)
    for source,target in zip(e.groups,retained):
        np.testing.assert_allclose(target.weight.x.array,.7*source.weight.x.array,atol=1e-15)
        np.testing.assert_array_equal(target.offset.x.array,source.offset.x.array)
        for a,b in zip(source.state.snapshot(),target.state.snapshot()):np.testing.assert_array_equal(a,b)
    try:e.commit(born)
    except ValueError:pass
    else:raise AssertionError('Stale commit accepted')
    capped=engine(cap=1)
    try:propose(capped,.003)
    except ValueError as error:assert 'cap reached' in str(error)
    else:raise AssertionError('Cap must stop instead of averaging history')
    assert capped.version==0
    with TemporaryDirectory(prefix='cohort-feedback-') as folder:
        feedback=MechanicalFeedback(engine(),interval_steps=1,transfer_mode='column_mass')
        summary=run_phase_field(config,static,Path(folder),feedback=feedback)
        assert summary['accepted_steps']==4 and summary['mechanical_updates']==4
        assert max(abs(row['cumulative_reference_volume_change']) for row in feedback.records)<1e-10
        retry_folder=Path(folder)/'retry';retry_folder.mkdir()
        retry=MechanicalFeedback(engine(),interval_steps=1,transfer_mode='column_mass')
        original_propose=retry.propose;calls=0
        def interrupted(*args,**kwargs):
            nonlocal calls
            trial=original_propose(*args,**kwargs);calls+=1
            if calls==1:raise RuntimeError('Injected failure after cohort solve')
            return trial
        with patch.object(retry,'propose',interrupted):
            recovered=run_phase_field(replace(config,dt_s=.05,max_dt_s=.05),static,retry_folder,feedback=retry)
        assert recovered['rejected_steps']==1 and recovered['accepted_steps']==4
        np.testing.assert_allclose(np.loadtxt(Path(folder)/'final_surface.csv',delimiter=',',skiprows=1),
            np.loadtxt(retry_folder/'final_surface.csv',delimiter=',',skiprows=1),atol=1e-9,rtol=0)
        np.testing.assert_allclose(retry.engine.result.W_field.x.array,feedback.engine.result.W_field.x.array,atol=.01,rtol=1e-7)
        assert len(retry.engine.groups)==len(feedback.engine.groups)
        np.testing.assert_allclose(np.loadtxt(Path(folder)/'phase_energy_history.csv',delimiter=',',skiprows=1),
            np.loadtxt(retry_folder/'phase_energy_history.csv',delimiter=',',skiprows=1),atol=1e-12,rtol=1e-7)
        assert (Path(folder)/'phi.xdmf').exists() and (Path(folder)/'mechanical_energy.xdmf').exists()
    for actual,expected in zip(initial.plastic_state.snapshot(),checkpoint):np.testing.assert_array_equal(actual,expected)
    report={'passed':True,'scope':'small-mesh numerical verification; attachment/removal assumptions are not physically validated',
        'checks':['spatial single-cohort equilibrium matches native J2','identical cohort split preserves displacement and stored energy',
            'attachment reference produces distinct spatial response','proposals and failed equilibrium preserve source histories','stress-free birth has zero elastic strain before re-equilibration',
            'failed coupled trial retries identically without extra cohorts',
            'proportional removal preserves surviving intrinsic histories','stale commit and cohort cap rejected','four real phase/mechanics steps conserve mapped volume','ParaView fields exported'],
        'synthetic_growth_reference_displacement_difference_nm':delta,'phase_summary':summary,
        'updates':feedback.records}
    path=Path('new/verification_results/cohort_mechanics.json');path.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='updates'},indent=2))


if __name__=='__main__':main()
