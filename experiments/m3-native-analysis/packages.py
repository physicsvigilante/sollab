"""Optional package trials, using the scratch Python environment."""
import os
import sys
from build import OUT, PM, HERE, REPO, PROFILE, OM, environment
from trajectory_checks import require_coverage

os.environ.update(environment())
os.environ["OPENMODELICALIBRARY"] = str(PROFILE/".openmodelica/libraries")
trial = sys.argv[1]
work = OUT/"inventory"/trial
work.mkdir(exist_ok=True)
if trial == "ompython":
    from OMPython import OMCSessionLocal, ModelicaSystemOMC
    session = OMCSessionLocal(omhome=str(OM))
    try:
        for expression in ['loadModel(Modelica,{"4.1.0"})',f'loadFile("{PM.as_posix()}")',
                           f'loadFile("{(REPO/"Sollab/package.mo").as_posix()}")']:
            print(expression,session.sendExpression(expression))
        model = ModelicaSystemOMC(work_directory=work, session=session)
        model.model(model_name="RopeRest",model_file=HERE/"RopeRest.mo")
        for mass in (2,3):
            model.setParameters(**{"mb.m":mass})
            result = model.linearize(lintime=0)
            print(mass,result.stateVars,result.x0,result.A)
            assert abs(result.A[1][0] + 16/(2+mass)) < 1e-6
    finally:
        session.sendExpression("quit()")
elif trial == "fmpy":
    from fmpy import simulate_fmu, read_model_description
    fmu = OUT/"inventory/fmi/PendulumRest.fmu"
    print(read_model_description(fmu).modelExchange)
    result=simulate_fmu(str(fmu),stop_time=0.01,output_interval=0.001,start_values={"seed":-2},output=["joint.phi","joint.w"])
    require_coverage(result["time"], 0.01, 0.001, "PendulumRest FMU")
    print(result[[0,-1]])
    assert abs(result["joint.phi"][-1]+1.37452073)<1e-6
elif trial == "casadi":
    import casadi as ca
    print(ca.__version__)
    for source in [OUT/"inventory/api/exchange.xml",OUT/"inventory/fmi/PendulumRest.fmu"]:
        try:
            if source.suffix == ".xml":
                dae=ca.DaeBuilder("pendulum")
                dae.load_fmi_description(str(source))
            else:
                dae=ca.DaeBuilder("pendulum",str(source),{})
            print(source,"symbolic",dae.symbolic(),"states",dae.x())
            print("ODE",dae.ode())
        except RuntimeError as exc:
            print(source,exc)
