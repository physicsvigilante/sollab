import OMJulia
src = @__DIR__
viewer = normpath(joinpath(src,"../../.."))
scratch = joinpath(viewer,"assessments/m3-2026-12-02/inventory/omjulia")
mkpath(scratch)
om=OMJulia.OMCSession(joinpath(ENV["OPENMODELICAHOME"],"bin/omc.exe"))
try
    println(OMJulia.sendExpression(om,"getVersion()"))
    OMJulia.sendExpression(om,"loadModel(Modelica,{\"4.1.0\"})")
    pm = joinpath(viewer,"m1-native/libraries/PlanarMechanics-8cfd91913caf663ee4b7918790165a266f477f95/PlanarMechanics/package.mo")
    OMJulia.loadFile(om,pm)
    OMJulia.ModelicaSystem(om,joinpath(src,"PendulumRest.mo"),"PendulumRest";customBuildDirectory=scratch)
    OMJulia.setParameters(om,Dict("seed"=>0,"spring.c"=>7))
    println(OMJulia.linearize(om;lintime=0))
    OMJulia.setParameters(om,Dict("seed"=>2))
    names, series=OMJulia.sensitivity(om,["spring.c"],["joint.phi"],[1e-4])
    println(names, " first sample ",series[1][1][1])
finally
    OMJulia.sendExpression(om,"quit()";parsed=false)
end
