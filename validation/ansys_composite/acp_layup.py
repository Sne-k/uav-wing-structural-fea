"""Carbon layup of the wing in Ansys ACP (Composite PrepPost), solved in MAPDL.

Skin [45/-45/0]s, webs [45/-45]s, ribs [0/90]s of T300/5208 (0.125 mm plies).
0 deg is the span direction for skins and webs and the chord direction for ribs.

VARIANT  mid    plies stacked symmetrically about the reference surface (as in wingfe)
         mould  plies stacked inward from the outer mould surface (how a wing is laid up)

Needs:  pip install ansys-acp-core     Usage: python acp_layup.py VARIANT MESH_FACTOR
Writes  ansys/acp/wing_acp_<variant>.acph5 and appends to mapdl_shell_results.csv
"""
import os
import shutil
import subprocess
import sys
import tempfile
import time

import ansys.acp.core as pyacp
from ansys.acp.core import material_property_sets as mps

import build_workbench_buckling as wb
import shell_mapdl as sm
from wingfe.materials import T300_5208 as P

REPO = wb.REPO


def build(cdb, project, exported, variant):
    acp = pyacp.launch_acp()
    m = acp.import_model(cdb, name="UAV wing", format="ansys:cdb", unit_system=pyacp.UnitSystemType.MKS)
    mat = m.create_material(
        name=P.name, ply_type="regular", density=mps.ConstantDensity(rho=P.rho),
        engineering_constants=mps.ConstantEngineeringConstants.from_orthotropic_constants(
            E1=P.E1, E2=P.E2, E3=P.E2, nu12=P.nu12, nu13=P.nu12, nu23=0.45, G12=P.G12, G31=P.G13, G23=P.G23),
        stress_limits=mps.ConstantStressLimits.from_orthotropic_constants(
            Xt=P.Xt, Xc=-P.Xc, Yt=P.Yt, Yc=-P.Yc, Zt=P.Yt, Zc=-P.Yc, Sxy=P.S12, Sxz=P.S12, Syz=P.S12))
    ud = m.create_fabric(name="T300/5208 UD 0.125 mm", material=mat, thickness=P.t)
    span = m.create_rosette(name="Span (0 deg = +Y)", dir1=(0, 1, 0), dir2=(-1, 0, 0))
    web = m.create_rosette(name="Web (0 deg = +Y)", dir1=(0, 1, 0), dir2=(0, 0, 1))
    rib = m.create_rosette(name="Rib (0 deg = chord)", dir1=(1, 0, 0), dir2=(0, 0, 1))
    parts = [("SKIN_U", span, sm.LAYUP["skin"], (0.12, 0.6, 0.018), (0, 0, -1)),
             ("SKIN_L", span, sm.LAYUP["skin"], (0.12, 0.6, -0.009), (0, 0, 1)),
             ("WEB1", web, sm.LAYUP["web"], (0.0625, 0.6, 0.004), (1, 0, 0)),
             ("WEB2", web, sm.LAYUP["web"], (0.16, 0.6, 0.003), (-1, 0, 0))]
    parts += [(f"RIB{k}", rib, sm.LAYUP["rib"], (0.1, k * sm.SPAN / 11, 0.004), (0, 1, 0)) for k in range(1, 12)]
    for name, ros, layup, point, normal in parts:
        es = m.element_sets[name]
        half = len(layup) // 2
        group = m.create_modeling_group(name=f"{name} [{'/'.join(map(str, layup[:half]))}]s")
        if variant == "mid":
            sides = [(1, layup[half:]), (-1, [-a for a in reversed(layup[:half])])]
        else:
            sides = [(1, layup)]
        for s, plies in sides:
            oss = m.create_oriented_selection_set(
                name=f"OSS {name}" + ("" if s > 0 else " reverse"), element_sets=[es], rosettes=[ros],
                orientation_point=point, orientation_direction=tuple(s * v for v in normal))
            for ang in plies:
                group.create_modeling_ply(name=f"{ang} deg", ply_material=ud, oriented_selection_sets=[oss],
                                          ply_angle=float(ang))
    m.update()
    n = len(m.modeling_groups)
    m.save(project)
    m.export_analysis_model(exported)
    acp.stop()
    return n


def main():
    variant, factor = sys.argv[1], float(sys.argv[2])
    w = tempfile.mkdtemp(prefix="acp_")
    print(w, "cdb", wb.write_cdb("al0.5", factor, w), flush=True)
    project, exported = os.path.join(w, f"wing_acp_{variant}.acph5"), os.path.join(w, "laminate.cdb")
    print("modeling groups", build(os.path.join(w, "wing.cdb"), project, exported, variant), flush=True)
    text, n = sm.deck("cfrp", factor)
    lines = text.splitlines()
    fc = [ln for ln in lines if ln.startswith("fc,1,")]
    solve_part = lines[lines.index("finish"):]
    out = ["/batch", "/prep7", "cdread,db,laminate,cdb", "*get,mmax,mat,0,num,max", "*do,im,1,mmax"]
    out += [ln.replace("fc,1,", "fc,im,") for ln in fc] + ["*enddo", "allsel"]
    out += open(os.path.join(w, "load.inp")).read().splitlines() + solve_part
    with open(os.path.join(w, "in.dat"), "w") as f:
        f.write("\n".join(out) + "\n")
    t0 = time.time()
    subprocess.run([sm.MAPDL, "-b", "-smp", "-np", "4", "-dir", w, "-j", "file", "-i", "in.dat", "-o", "out.txt"], cwd=w,
                   capture_output=True)
    sm.record(sm.read_row(w, f"cfrp-ACP-{variant}", factor, n, time.time() - t0))
    dest = os.path.join(REPO, "ansys", "acp")
    os.makedirs(dest, exist_ok=True)
    shutil.copy(project, dest)
    shutil.copy(exported, os.path.join(dest, f"laminate_{variant}.cdb"))      # for build_workbench_buckling.py


if __name__ == "__main__":
    main()
