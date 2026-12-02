"""Run the native option inventory. The optional LinearSystems2 checkout stays in scratch."""
from contextlib import ExitStack
from pathlib import Path
import subprocess
from build import OUT, HERE, REPO, OM, PROFILE, PM, environment
from native_toolchain import require_effective_overrides, require_overrides_applied


def mos(directory, statements):
    directory.mkdir(exist_ok=True, parents=True)
    (directory / "trial.mos").write_text("\ngetErrorString();\n".join(statements)+"\ngetErrorString();\n")
    env=environment()
    env.update(TEMP=str(directory), TMP=str(directory))
    log_path = directory / "trial.log"
    with log_path.open("w") as log:
        subprocess.run([OM/"bin/omc.exe","trial.mos"],cwd=directory,env=env,stdout=log,stderr=subprocess.STDOUT,timeout=180,check=True)
    require_overrides_applied(log_path.read_text())


def inventory():
    dest=Path("S:/inventory")
    common=['loadModel(Modelica,{"4.1.0"});']+[f'loadFile("{p.as_posix()}");' for p in
        (PM, REPO/"Sollab/package.mo", HERE/"PendulumRest.mo", HERE/"RopeRest.mo")]
    for lang in ("python","matlab","julia","modelica"):
        case = "RopeRest" if lang=="modelica" else "PendulumRest"
        mos(dest/lang, common+[f'setCommandLineOptions("--linearizationDumpLanguage={lang} --generateSymbolicLinearization");',
                               f'linearize({case},stopTime=0);'])
    ls=OUT/"LinearSystems2/Modelica_LinearSystems2/package.mo"
    tasks=['getParameterValue(PendulumRest,"seed");','setParameterValue(PendulumRest,seed,-2.0);',
           'getParameterValue(PendulumRest,"seed");','getEquationCount(PendulumRest);',
           'getNthEquation(PendulumRest,1);','getNthInitialEquation(PendulumRest,1);',
           'getModelInstance(PendulumRest);',
           'dumpXMLDAE(PendulumRest,"stateSpace",addSolvingInfo=true,addMathMLCode=true);',
           'translateModelXML(PendulumRest,"exchange");',
           'Modelica.Math.Matrices.eigenValues([0,1;2.81,0]);']
    if ls.exists():
        tasks.extend([f'loadFile("{ls.as_posix()}");',
                      'Modelica_LinearSystems2.Math.Matrices.eigenValuesAsRealMatrix([0,1;2.81,0]);',
                      'Modelica_LinearSystems2.Math.Matrices.eigenValuesAsRealMatrix([0,1;2.81,0],false);'])
    mos(dest/"api",common+tasks)
    old=OUT.parent/"phase2b-2026-12-02/astra-linearize/round2"
    if (old/"EdgeTiltLeg.mo").exists():
        mos(dest/"edge_symbolic",common+[f'loadFile("{(old/name).as_posix()}");' for name in ("Edge.mo","EdgeTiltLeg.mo")]+
            ['setCommandLineOptions("--generateSymbolicLinearization --linearizationDumpLanguage=python");',
             'linearize(EdgeTiltLeg,stopTime=0);'])
    mos(dest/"pendulum_ida",common+[f'loadFile("{(HERE/"PendulumSensitivity.mo").as_posix()}");',
        'setCommandLineOptions("--calculateSensitivities");',
        'simulate(PendulumSensitivity,stopTime=0.1,method="ida",simflags="-idaSensitivity",outputFormat="csv");'])
    mos(dest/"homotopy",['loadString("model H Real q(start=1); equation 0=homotopy(actual=q^3-8,simplified=q-1); end H;");',
                         'simulate(H,stopTime=0.01,outputFormat="csv",simflags="-homotopyOnFirstTry -lv=LOG_INIT,LOG_INIT_HOMOTOPY");'])
    mos(dest/"optimize",['setCommandLineOptions("-g=Optimica");',
                         'loadString("optimization Integrator(objective=(x-1)^2, startTime=0, finalTime=1) Real x(start=0,fixed=true); input Real u(min=0,max=2); equation der(x)=u; end Integrator;");',
                         'optimize(Integrator,numberOfIntervals=10,outputFormat="csv");'])
    mos(dest/"dae",common+['setCommandLineOptions("-d=backenddaeinfo,bltdump,dummyselect --daeMode");',
        'simulate(PendulumRest,stopTime=0.01,method="ida",outputFormat="csv");'])
    (dest / "simulate_twice/PendulumRest_res.mat").unlink(missing_ok=True)
    mos(dest/"simulate_twice",common+['simulate(PendulumRest,stopTime=0.01,outputFormat="csv");',
        'simulate(PendulumRest,stopTime=0.01,outputFormat="mat",simflags="-override=seed=-2");'])
    require_effective_overrides(dest / "simulate_twice/PendulumRest_res.mat", {"seed": -2})
    mos(dest/"fmi",common+['buildModelFMU(PendulumRest,version="2.0",fmuType="me");'])
    for key, flags in {
        "help_init":["-help=iim"],"help_steady":["-help=steadyState"],
        "forced":["-iim=symbolic","-homotopyOnFirstTry","-lv=LOG_INIT"],
        "steady":["-iim=steadyState","-lv=LOG_INIT"],
        "none":["-iim=none","-lv=LOG_INIT"],
        "file":["-overrideFile=pars.txt","-lv=LOG_INIT","-outputFormat=mat"]}.items():
        root=dest/key
        root.mkdir(exist_ok=True)
        (root/"pars.txt").write_text("spring.c=7\nseed=-2\n")
        model=OUT/"PendulumRest"
        result = "probe.mat" if key == "file" else "probe.csv"
        (root / result).unlink(missing_ok=True)
        args=[model/"PendulumRest.exe","-inputPath="+str(model),"-r="+result,"-l=0",*flags]
        with (root/"runtime.log").open("w") as log:
            proc=subprocess.run(args,cwd=root,env=environment(),stdout=log,stderr=subprocess.STDOUT)
        (root/"exit.txt").write_text(str(proc.returncode))
        require_overrides_applied((root / "runtime.log").read_text())
        if key == "file":
            proc.check_returncode()
            require_effective_overrides(root / result, {"spring.c": 7, "seed": -2})


if __name__=="__main__":
    with ExitStack() as stack:
        for drive,path in [("S:",OUT),("L:",PROFILE/".openmodelica/libraries")]:
            subprocess.run(["subst",drive,str(path)],check=True)
            stack.callback(subprocess.run,["subst",drive,"/D"],check=True)
        inventory()
