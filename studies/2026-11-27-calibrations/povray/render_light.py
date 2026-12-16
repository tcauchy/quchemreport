"""Lighting tests on the acetone HOMO: plain (current), specular, SSAO, shadows, combinations."""
import sys, time, numpy as np, vtk
from mayavi import mlab
from tvtk.api import tvtk
from quchemreport.visualization_engine import visu_mayavi as vm
from quchemreport.utility_services import parameters as P
npz, outdir = sys.argv[1], sys.argv[2]
d = np.load(npz)
geom, pairs, Z = d["geom"].tolist(), d["pairs"].tolist(), d["Z"].tolist()
pos, neg = P.hex_to_rgb(sys.argv[3] if len(sys.argv) > 3 else "#66003C"), P.hex_to_rgb("#FFEBDC")
tag0 = (sys.argv[3] if len(sys.argv) > 3 else "#66003C").strip("#")

def scene():
    fig = vm._init_scene(geom, pairs, Z)
    cp, cn = vm.CalcCutOff(d["mo"], IsoContourPercent=20)
    src = mlab.pipeline.scalar_field(d["mx"], d["my"], d["mz"], d["mo"], figure=fig)
    vm._iso_surfaces(src, fig, [(cp, pos), (cn, neg)])
    return fig

def actors(fig):
    ren = tvtk.to_vtk(fig.scene.renderer)
    acts = ren.GetActors(); acts.InitTraversal()
    return ren, [acts.GetNextActor() for _ in range(acts.GetNumberOfItems())]

def specular(fig, s=0.5, power=40, ambient=0.0):
    ren, acts = actors(fig)
    for a in acts:
        p = a.GetProperty(); p.SetInterpolationToPhong()
        p.SetSpecular(s); p.SetSpecularPower(power); p.SetSpecularColor(1, 1, 1)
        if ambient:
            p.SetAmbient(ambient); p.SetDiffuse(1 - ambient)

def ssao(fig, radius=1.5):
    ren, acts = actors(fig)
    for a in acts:
        p = a.GetProperty(); p.SetAmbient(0.35); p.SetDiffuse(0.75)
    steps = vtk.vtkRenderStepsPass()
    s = vtk.vtkSSAOPass(); s.SetRadius(radius); s.SetBias(0.01); s.SetKernelSize(128); s.BlurOn()
    s.SetDelegatePass(steps)
    ren.SetPass(s)

def shadows(fig):
    ren, acts = actors(fig)
    shadows = vtk.vtkShadowMapPass()
    seq = vtk.vtkSequencePass(); passes = vtk.vtkRenderPassCollection()
    passes.AddItem(shadows.GetShadowMapBakerPass()); passes.AddItem(shadows); seq.SetPasses(passes)
    cam = vtk.vtkCameraPass(); cam.SetDelegatePass(seq)
    ren.SetPass(cam)

variants = {"1_actuel": [], "2_speculaire": [specular], "3_ssao": [ssao],
            "4_spec_ssao": [lambda f: specular(f, ambient=0.3), ssao], "5_ombres": [specular, shadows]}
for name, fs in variants.items():
    t = time.time()
    fig = scene()
    for f in fs:
        f(fig)
    vm.fit_camera(fig, vm.views_of(geom, pairs, Z)[0])
    mlab.savefig(f"{outdir}/{tag0}_{name}.png", figure=fig, size=(700, 700))
    mlab.close(fig)
    print(name, f"{time.time() - t:.1f} s")
