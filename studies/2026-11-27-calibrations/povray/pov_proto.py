"""Prototype: VTK scene -> POV-Ray file with our camera and lights, then render."""
import sys, os, re, locale, subprocess, time, numpy as np
from mayavi import mlab
from tvtk.api import tvtk
from quchemreport.visualization_engine import visu_mayavi as vm
from quchemreport.utility_services import parameters as P

POVRAY = "/home/mcadmin/povray_env_20261126/bin/povray"

def vec(v):
    return "<%.6f, %.6f, %.6f>" % tuple(v)

VARIANTS = {  # gamma, ambient, key shadow (none|hard|area), radiosity, fill shadowless
    "plain":   (1.0, 0.0, "hard", False),
    "gamma":   (2.2, 0.0, "none", False),
    "g_hard":  (2.2, 0.12, "hard", False),
    "g_area":  (2.2, 0.12, "area", False),
    "g_rad":   (2.2, 0.0, "area", True),
}

def export_pov(fig, path, variant="plain"):
    if variant in VARIANTS:
        gamma, ambient, key_shadow, radiosity = VARIANTS[variant]; scale, rad_b = 1.0, 1.0
    else:   # e.g. "g1_s0.6_a0.1_area_r0.4": gamma 1, lights x0.6, ambient 0.1, area shadow, radiosity 0.4
        f = variant.split("_")
        gamma = 1.0 if "g1" in f else 2.2
        scale = float(next((x[1:] for x in f if x.startswith("s")), 1))
        ambient = float(next((x[1:] for x in f if x.startswith("a") and x != "area"), 0))
        key_shadow = "area" if "area" in f else "hard" if "hard" in f else "none"
        rad_b = float(next((x[1:] for x in f if x.startswith("r")), 0))
        radiosity = rad_b > 0
    renderer = tvtk.to_vtk(fig.scene.renderer)
    fig.scene.render()
    old = locale.setlocale(locale.LC_NUMERIC)
    locale.setlocale(locale.LC_NUMERIC, "C")
    acts = renderer.GetActors(); acts.InitTraversal()
    acts = [acts.GetNextActor() for _ in range(acts.GetNumberOfItems())]
    saved = [(a.GetProperty().GetSpecular(), a.GetProperty().GetSpecularPower()) for a in acts]
    for a in acts:   # vtkProperty.GetColor mixes the specular white into the colour
        a.GetProperty().SetSpecular(0.0)
    try:
        fig.scene.save_povray(path)
    finally:
        locale.setlocale(locale.LC_NUMERIC, old)
        for a, (sp, pw) in zip(acts, saved):
            a.GetProperty().SetSpecular(sp)
    body = open(path).read()
    body = body[body.index("mesh2"):]
    kw = "srgbf" if gamma == 1.0 else "rgbf"
    body = re.sub(r"color rgbf <([^,]+), ([^,]+), (\S+) (\S+)>", r"color %s <\1, \2, \3, \4>" % kw, body)
    body = re.sub(r"ambient 0.000000  diffuse 1.000000[^\n]*", "ambient %.3f diffuse %.3f phong %.2f phong_size %d" % (
        ambient, 1.0 - ambient, vm.SPECULAR, vm.SPECULAR_POWER), body)
    cam = renderer.GetActiveCamera()
    rad = ("radiosity { pretrace_start 0.08 pretrace_end 0.005 count 200 nearest_count 10 error_bound 0.4 "
           "recursion_limit 1 low_error_factor 0.5 gray_threshold 0 brightness %.2f always_sample off }" % rad_b) if radiosity else ""
    head = ["#version 3.7;",
            "global_settings { assumed_gamma %.1f ambient_light rgb <1, 1, 1> %s }" % (gamma, rad),
            "background { color rgb <1, 1, 1> }",
            "camera { perspective location %s sky %s up <0, 1, 0> right <-1, 0, 0> angle %.6f look_at %s }" % (
                vec(cam.GetPosition()), vec(cam.GetViewUp()), cam.GetViewAngle(), vec(cam.GetFocalPoint()))]
    if radiosity:   # white sky sphere: the light that radiosity gathers (ambient occlusion)
        head.append("sky_sphere { pigment { color rgb <1, 1, 1> } }")
    lights = renderer.GetLights(); lights.InitTraversal()
    first = True
    for _ in range(lights.GetNumberOfItems()):
        l = lights.GetNextItem()
        if not l.GetSwitch() or l.GetIntensity() == 0:
            continue
        pos, foc = np.array(l.GetTransformedPosition()), np.array(l.GetTransformedFocalPoint())
        d = (pos - foc) / np.linalg.norm(pos - foc)
        far = np.array(cam.GetFocalPoint()) + 1000 * d
        k = l.GetIntensity() * scale
        extra = "parallel point_at %s" % vec(cam.GetFocalPoint())
        if not first or key_shadow == "none":
            extra += " shadowless"
        elif key_shadow == "area":
            u = np.cross(d, [0, 0, 1.0]); u /= np.linalg.norm(u); v = np.cross(d, u)
            extra = "area_light %s, %s, 6, 6 adaptive 1 jitter circular orient" % (vec(40 * u), vec(40 * v))
        head.append("light_source { %s color rgb <%.3f, %.3f, %.3f> %s }" % (vec(far), k, k, k, extra))
        first = False
    open(path, "w").write("\n".join(head) + "\n\n" + body)

def render(pov, png, size):
    t = time.time()
    r = subprocess.run([POVRAY, "+I" + pov, "+O" + png, "+W%d" % size, "+H%d" % size, "+A0.1", "+AM2", "+R3",
                        "-D", "+FN", "-GA", "+WT8"], capture_output=True, text=True)
    if r.returncode:
        print(r.stderr[-2000:])
    return time.time() - t

if __name__ == "__main__":
    npz, out = sys.argv[1], sys.argv[2]
    variants = sys.argv[3:] or ["plain"]
    d = np.load(npz)
    vm.set_specular(0.5)
    geom, pairs, Z = d["geom"].tolist(), d["pairs"].tolist(), d["Z"].tolist()
    fig = vm._init_scene(geom, pairs, Z)
    cp, cn = vm.CalcCutOff(d["mo"], IsoContourPercent=20)
    src = mlab.pipeline.scalar_field(d["mx"], d["my"], d["mz"], d["mo"], figure=fig)
    vm._iso_surfaces(src, fig, [(cp, P.surface_colors["MO"]["positive"]), (cn, P.surface_colors["MO"]["negative"])])
    vm.fit_camera(fig, vm.views_of(geom, pairs, Z)[0])
    mlab.savefig(out + "_vtk.png", figure=fig, size=(700, 700))
    for v in variants:
        export_pov(fig, out + f"_{v}.pov", v)
        print(v, "%.1f s" % render(out + f"_{v}.pov", out + f"_{v}.png", 700))
