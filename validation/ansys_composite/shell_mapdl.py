"""All-shell model of the wing solved in Ansys MAPDL: static, linear buckling, modal.

The mesh is the conforming shell mesh of wingfe/wing.py (skin, webs and ribs share
nodes), written out as SHELL181 elements, so Ansys and wingfe can be compared at the
same mesh and the buckling factor can be checked for mesh convergence.

Usage:  python validation/ansys_composite/shell_mapdl.py DESIGN MESH_FACTOR [...]
        DESIGN: al<skin mm> (webs 1.5, ribs 1.0 mm) or cfrp
        e.g.    al0.5 1 al0.5 2 al0.5 3 cfrp 2
Appends to validation/ansys_composite/mapdl_shell_results.csv
"""
import csv
import os
import subprocess
import sys
import tempfile
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from wingfe.aero import lifting_line  # noqa: E402
from wingfe.materials import AL6061_T6, T300_5208, isotropic_section  # noqa: E402
from wingfe.wing import SPAN, Mesh, build_wing, chord  # noqa: E402

AWP = os.environ.get("AWP_ROOT261", r"D:\apps\ANSYS\ANSYS Inc\ANSYS Student\v261")
MAPDL = os.path.join(AWP, "ansys", "bin", "winx64", "MAPDL.exe")
L_ULT = 6.0 * 5.0 * 9.81 / 2
TYPES = {"skin_upper": 1, "skin_lower": 2, "web1": 3, "web2": 4, "rib": 5}
LAYUP = {"skin": [45, -45, 0, 0, -45, 45], "web": [45, -45, -45, 45], "rib": [0, 90, 90, 0]}
OUT = os.path.join(HERE, "mapdl_shell_results.csv")
FIELDS = ["design", "mesh", "nodes", "mass_kg", "reaction_N", "tip_w_ult_mm", "tsai_wu_RF", "lambda1", "lambda2",
          "lambda3", "peak_x", "peak_y", "peak_z", "f_Hz", "seconds", "tsai_wu_RF_beyond_y0.05"]


def mesh_arrays(factor):
    dummy = isotropic_section(AL6061_T6, 1e-3)
    m, info = build_wing(Mesh().scaled(factor), sections={"skin": dummy, "web": dummy, "rib": dummy})
    elems = []
    for conn, grp in m.elements:
        conn = [int(c) for c in conn]
        if len(set(conn)) == 3:                 # degenerate quad -> I,J,K,K (same normal)
            while conn[2] != conn[3]:
                conn = conn[1:] + conn[:1]
        elems.append((TYPES[grp], conn))
    return m.nodes, elems, info


def upper_skin_forces(nodes, elems):
    """Consistent vertical nodal forces of the design ultimate lift (2x2 Gauss)."""
    ys, shape, _, _ = lifting_line(chord, SPAN)
    C = np.array([c for t, c in elems if t == 1])
    X = nodes[C]
    F = np.zeros(len(nodes))
    g = 1 / np.sqrt(3)
    sx, sy = np.array([-1, 1, 1, -1]), np.array([-1, -1, 1, 1])
    for a, b in ((-g, -g), (g, -g), (g, g), (-g, g)):
        N = 0.25 * (1 + a * sx) * (1 + b * sy)
        da, db = 0.25 * sx * (1 + b * sy), 0.25 * sy * (1 + a * sx)
        ta, tb = np.einsum("i,eij->ej", da, X), np.einsum("i,eij->ej", db, X)
        area_z = np.abs(ta[:, 0] * tb[:, 1] - ta[:, 1] * tb[:, 0])
        p = np.einsum("i,eij->ej", N, X)
        c = chord(p[:, 1])
        dp = L_ULT * np.interp(p[:, 1], ys, shape) / c * 3 * (1 - np.clip(p[:, 0] / c, 0, 1))**2
        for k in range(4):
            np.add.at(F, C[:, k], N[k] * dp * area_z)
    return F * L_ULT / F.sum()


def sections_apdl(design):
    if design.startswith("al"):
        a = AL6061_T6
        s = [f"mp,ex,1,{a.E}", f"mp,prxy,1,{a.nu}", f"mp,dens,1,{a.rho}"]
        for i, t in enumerate((float(design[2:]), float(design[2:]), 1.5, 1.5, 1.0), 1):
            s += [f"sectype,{i},shell", f"secdata,{t * 1e-3},1,0,3", "secoffset,mid"]
        return s
    p = T300_5208
    s = [f"mp,ex,1,{p.E1}", f"mp,ey,1,{p.E2}", f"mp,ez,1,{p.E2}", f"mp,prxy,1,{p.nu12}", f"mp,prxz,1,{p.nu12}",
         "mp,pryz,1,0.45", f"mp,gxy,1,{p.G12}", f"mp,gxz,1,{p.G13}", f"mp,gyz,1,{p.G23}", f"mp,dens,1,{p.rho}",
         f"fc,1,s,xten,{p.Xt}", f"fc,1,s,xcmp,{-p.Xc}", f"fc,1,s,yten,{p.Yt}", f"fc,1,s,ycmp,{-p.Yc}",
         f"fc,1,s,zten,{p.Yt}", f"fc,1,s,zcmp,{-p.Yc}", f"fc,1,s,xy,{p.S12}", f"fc,1,s,yz,{p.S12}", f"fc,1,s,xz,{p.S12}"]
    for i, part in enumerate(("skin", "skin", "web", "web", "rib"), 1):
        s.append(f"sectype,{i},shell")
        s += [f"secdata,{p.t},1,{ang},3" for ang in LAYUP[part]] + ["secoffset,mid"]
    return s


def deck(design, factor, load=1.0):
    nodes, elems, info = mesh_arrays(factor)
    F = upper_skin_forces(nodes, elems) * load
    s = ["/batch", "/prep7"] + [f"et,{i},181,,,2" for i in range(1, 6)] + [f"keyopt,{i},8,1" for i in range(1, 6)]
    s += sections_apdl(design)
    s += ["local,11,0,0,0,0,90", "csys,0"]                       # x' = +Y (span): 0 deg for skin and webs
    s += [f"n,{i + 1},{x:.9g},{y:.9g},{z:.9g}" for i, (x, y, z) in enumerate(nodes)]
    last = 0
    for t, c in sorted(elems, key=lambda e: e[0]):
        if t != last:
            s += [f"type,{t}", f"secnum,{t}", "mat,1", f"esys,{0 if t == 5 else 11}"]
            last = t
        s.append("e," + ",".join(str(k + 1) for k in c))
    s += [f"d,{n + 1},all" for n in info["root"]]
    s += [f"f,{i + 1},fz,{v:.9g}" for i, v in enumerate(F) if v]
    tip = info["tip"]
    le, te = tip[np.argmin(nodes[tip, 0])] + 1, tip[np.argmax(nodes[tip, 0])] + 1
    s += ["finish", "/solu", "antype,static", "pstres,on", "irlf,-1", "irlf,0", "solve", "finish", "/post1", "set,last",
          "*get,ms,elem,0,mtot,x", f"*get,u1,node,{le},u,z", f"*get,u2,node,{te},u,z", "tw=(u1+u2)/2",
          "nsel,s,loc,y,-1e-6,1e-6", "fsum", "*get,rz,fsum,0,item,fz", "allsel", "fi=0", "ff=0"]
    if design == "cfrp":
        s += ["fctyp,dele,all", "fctyp,add,twsi", "layer,fcmax", "*do,it,1,4",      # one part at a time: no averaging across joints
              "esel,s,type,,it", "nsle", "nsort,fail,twsi", "*get,fit,sort,0,max", "*if,fit,gt,fi,then", "fi=fit",
              "*endif", "nsel,r,loc,y,0.05,2",     # again, away from the clamped corner
              "nsort,fail,twsi", "*get,fit,sort,0,max", "*if,fit,gt,ff,then", "ff=fit", "*endif", "allsel", "*enddo"]
    s += ["finish", "/solu", "antype,buckle", "bucopt,lanb,3,0,200,range", "mxpand,3", "solve", "finish", "/post1",
          "*dim,la,array,3", "*do,i,1,3", "set,1,i", "*get,la(i),active,0,set,freq", "*enddo", "set,1,1",
          "nsort,u,sum", "*get,nm,sort,0,imax", "px=nx(nm)", "py=ny(nm)", "pz=nz(nm)", "finish",
          "/solu", "antype,modal", "pstres,off", "modopt,lanb,8", "mxpand,8", "fdele,all,all", "solve", "finish", "/post1",
          "*dim,fr,array,8", "*do,i,1,8", "*get,fr(i),mode,i,freq", "*enddo",
          "*cfopen,res,txt", "*vwrite,rz,tw,fi,la(1),la(2),la(3),px,py,pz", "(9E16.7)",
          "*vwrite,fr(1),fr(2),fr(3),fr(4),fr(5),fr(6),fr(7),fr(8)", "(8E16.7)", "*vwrite,ms,ff", "(2E16.7)", "*cfclos", "finish"]
    return "\n".join(s) + "\n", len(nodes)


def solve(design, factor, load=1.0, keep=None):
    text, n = deck(design, factor, load)
    d = keep or tempfile.mkdtemp(prefix="shell_")
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "in.dat"), "w") as f:
        f.write(text)
    t0 = time.time()
    subprocess.run([MAPDL, "-b", "-smp", "-np", "4", "-dir", d, "-j", "file", "-i", "in.dat", "-o", "out.txt"], cwd=d,
                   capture_output=True)
    return read_row(d, design, factor, n, time.time() - t0)


def read_row(d, design, factor, n, seconds):
    res = os.path.join(d, "res.txt")
    if not os.path.exists(res):
        errs = [ln for ln in open(os.path.join(d, "out.txt"), errors="ignore").read().splitlines()]
        i = next((k for k, ln in enumerate(errs) if "ERROR" in ln), len(errs) - 15)
        raise RuntimeError(d + "\n" + "\n".join(errs[i:i + 12]))
    a, b, c = [[float(v) for v in ln.split()] for ln in open(res)]
    row = [design, factor, n, round(c[0], 4), round(a[0], 2), round(a[1] * 1e3, 3), round(1 / a[2], 2) if a[2] else "",
           *(round(v, 3) for v in a[3:6]), *(round(v, 3) for v in a[6:9]), " ".join(f"{v:.1f}" for v in b),
           round(seconds), round(1 / c[1], 2) if c[1] else ""]
    return row


def record(row):
    print(row, flush=True)
    new = not os.path.exists(OUT)
    with open(OUT, "a", newline="") as f:
        w = csv.writer(f)
        if new:
            w.writerow(FIELDS)
        w.writerow(row)


if __name__ == "__main__":
    for design, factor in zip(sys.argv[1::2], sys.argv[2::2]):
        record(solve(design, float(factor)))
