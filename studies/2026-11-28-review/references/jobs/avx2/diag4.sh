#!/bin/bash
# Minimal VTK render under Xvfb on a node without AVX2: default Mesa driver, then softpipe.
export PATH=/applis/conda_envs/quchemreport/bin:/usr/bin:$PATH PYTHONDONTWRITEBYTECODE=1
hostname; dpkg -l 'libgl1-mesa-dri' 'libllvm*' 2>/dev/null | awk '/^ii/{print $2, $3}'
cat > /tmp/vtk_min_$$.py <<'PY'
import vtk
s = vtk.vtkSphereSource(); m = vtk.vtkPolyDataMapper(); m.SetInputConnection(s.GetOutputPort())
a = vtk.vtkActor(); a.SetMapper(m); r = vtk.vtkRenderer(); r.AddActor(a)
w = vtk.vtkRenderWindow(); w.SetOffScreenRendering(1); w.AddRenderer(r); w.Render()
print("render ok:", w.ReportCapabilities().splitlines()[1:3])
PY
for drv in default softpipe; do
  if [ $drv = default ]; then unset GALLIUM_DRIVER; else export GALLIUM_DRIVER=softpipe; fi
  xvfb-run -a python /tmp/vtk_min_$$.py 2>&1 | grep -v pkg_resources | tail -3; echo "$drv rc=${PIPESTATUS[0]}"
done
rm -f /tmp/vtk_min_$$.py
