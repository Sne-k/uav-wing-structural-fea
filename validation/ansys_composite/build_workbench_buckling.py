"""Workbench project: aluminium shell wing, Static Structural -> linked Eigenvalue Buckling.

1. MAPDL writes the wingfe shell mesh with sections, material and components to a .cdb file.
2. A Workbench journal builds External Model -> Static Structural -> Eigenvalue Buckling.
3. A Mechanical script clamps the root, applies the design ultimate load on the upper skin
   (APDL command objects), solves both systems and exports values and images.

Usage: python validation/ansys_composite/build_workbench_buckling.py [skin_mm] [mesh_factor] [laminate.cdb]
With a laminate .cdb exported by ACP (acp_layup.py, same mesh factor) the carbon wing is analysed instead.
Project: ansys/buckling_<al|cfrp>/     Results: results/buckling_<al|cfrp>/
"""
import os
import shutil
import subprocess
import sys
import tempfile

import shell_mapdl as sm

REPO = os.path.abspath(os.path.join(sm.HERE, "..", ".."))
RUNWB2 = os.path.join(sm.AWP, "Framework", "bin", "Win64", "RunWB2.exe")

MECH = r'''
import os, traceback, System
log = open(os.path.join(OUT_DIR, "mech.txt"), "w")
def say(t):
    log.write(t + "\n"); log.flush()
def image(r, name):
    try:
        r.Activate()
        Graphics.Camera.SetSpecificViewOrientation(ViewOrientationType.Iso)
        Graphics.Camera.SetFit()
        s = Ansys.Mechanical.Graphics.GraphicsImageExportSettings()
        s.Resolution = GraphicsResolutionType.EnhancedResolution
        s.Background = GraphicsBackgroundType.White
        s.Width = 1600; s.Height = 900; s.CurrentGraphicsDisplay = False
        Graphics.ExportImage(os.path.join(OUT_DIR, name + ".png"), GraphicsImageExportFormat.PNG, s)
    except Exception:
        say("image failed " + name + traceback.format_exc())
try:
    m = ExtAPI.DataModel.Project.Model
    say("nodes %s elements %s" % (m.Mesh.Nodes, m.Mesh.Elements))
    if m.NamedSelections:
        say("named selections: " + ", ".join([n.Name for n in m.NamedSelections.Children]))
    st = [a for a in m.Analyses if str(a.AnalysisType) == "Static"][0]
    bu = [a for a in m.Analyses if "uckling" in str(a.AnalysisType)][0]
    st.AnalysisSettings.WeakSprings = WeakSpringsType.Off
    c = st.AddCommandSnippet(); c.Name = "Clamp root and apply design load"
    c.Input = open(os.path.join(OUT_DIR, "load.inp")).read()
    d = st.Solution.AddTotalDeformation()
    bu.AnalysisSettings.MaximumModesToFind = 3
    try:
        E = type(bu.AnalysisSettings.IncludeNegativeLoadMultiplier); say(str(list(System.Enum.GetNames(E))))
        bu.AnalysisSettings.IncludeNegativeLoadMultiplier = System.Enum.Parse(E, "No")      # upward lift only
    except Exception:
        say("negative multiplier option: " + traceback.format_exc()[-200:])
    modes = []
    for i in (1, 2, 3):
        t = bu.Solution.AddTotalDeformation(); t.Mode = i; modes.append(t)
    st.Solve(True); say("static state %s" % st.Solution.Status)
    say("static max deformation %s" % d.Maximum)
    bu.Solve(True); say("buckling state %s" % bu.Solution.Status)
    for t in modes:
        for p in ("LoadMultiplier", "ReportedLoadMultiplier", "ReportedFrequency"):
            try:
                say("mode %s %s = %s" % (t.Mode, p, getattr(t, p)))
            except Exception:
                pass
    image(d, "static_total_deformation"); image(modes[0], "buckling_mode1"); image(modes[1], "buckling_mode2")
except Exception:
    say("FAILED " + traceback.format_exc())
log.close()
'''

JOURNAL = r'''# encoding: utf-8
SetScriptVersion(Version="26.1.174")
log = open(r"@W@\wb.txt", "w")
try:
    ext = GetTemplate(TemplateName="External Model").CreateSystem()
    f = ext.GetContainer(ComponentName="Setup").AddDataFile(FilePath=r"@W@\wing.cdb")
    ec = ext.GetComponent(Name="Setup")
    ec.Update()
    st = GetTemplate(TemplateName="Static Structural", Solver="ANSYS").CreateSystem(Position="Right", RelativeTo=ext)
    ec.TransferData(TargetComponent=st.GetComponent(Name="Model"))
    try:
        ec.TransferData(TargetComponent=st.GetComponent(Name="Engineering Data"))
    except Exception as e:
        log.write("eng data link: %s\n" % e)
    bu = GetTemplate(TemplateName="Linear Buckling", Solver="ANSYS").CreateSystem(
        ComponentsToShare=[st.GetComponent(Name=n) for n in ("Engineering Data", "Model")],
        DataTransferFrom=[Set(FromComponent=st.GetComponent(Name="Solution"), TransferName=None, ToComponentTemplate=GetComponentTemplate(Name="SimulationSetupCellTemplate_StructuralBucklingANSYS"))],
        Position="Right", RelativeTo=st)
    st.DisplayText = "Al shell wing: static"; bu.DisplayText = "Al shell wing: buckling"
    log.write("systems built\n"); log.flush()
    Save(FilePath=r"@W@\@NAME@.wbpj", Overwrite=True)
    log.write("project saved\n"); log.flush()
    for n in ("Engineering Data", "Model"):
        st.GetComponent(Name=n).Refresh()
        log.write("refreshed %s\n" % n); log.flush()
    model = st.GetContainer(ComponentName="Model")
    model.Edit()
    log.write("mechanical open\n"); log.flush()
    model.SendCommand(Language="Python", Command='OUT_DIR = r"@W@"\n' + open(r"@W@\mech.py").read())
    model.Exit()
    Save(Overwrite=True)
    log.write("saved\n")
except Exception as e:
    log.write("FAILED %s\n" % e)
log.close()
'''


def write_cdb(design, factor, folder):
    """Mesh, sections and components as .cdb; loads and supports as APDL commands (load.inp)."""
    text, _ = sm.deck(design, factor)
    lines = text.splitlines()
    pre = [ln for ln in lines[:lines.index("finish")] if not ln.startswith(("d,", "f,"))]
    pre += ["allsel"]
    for name, t in (("SKIN_U", 1), ("SKIN_L", 2), ("WEB1", 3), ("WEB2", 4), ("RIBS", 5)):
        pre += [f"esel,s,type,,{t}", f"cm,{name},elem"]
    for k in range(1, 12):                       # one component per rib (rib 11 closes the tip)
        y = k * sm.SPAN / 11
        pre += ["cmsel,s,RIBS", f"esel,r,cent,y,{y - 1e-4},{y + 1e-4}", f"cm,RIB{k},elem"]
    pre += ["allsel", "nsel,s,loc,y,-1e-6,1e-6", "cm,ROOT,node", "allsel", "cdwrite,db,wing,cdb", "finish"]
    with open(os.path.join(folder, "cdb.dat"), "w") as f:
        f.write("\n".join(pre) + "\n")
    subprocess.run([sm.MAPDL, "-b", "-smp", "-np", "2", "-dir", folder, "-j", "cdb", "-i", "cdb.dat", "-o", "cdb.out"],
                   cwd=folder, capture_output=True)
    # loads addressed by position, so they do not depend on Workbench keeping the node numbers
    nodes, _, _ = sm.mesh_arrays(factor)
    out = ["nsel,s,loc,y,-1e-6,1e-6", "d,all,all", "allsel"]
    for ln in lines:
        if ln.startswith("f,"):
            _, n, _, v = ln.split(",")
            x, y, z = nodes[int(n) - 1]
            out.append(f"f,node({x:.9g},{y:.9g},{z:.9g}),fz,{v}")
    with open(os.path.join(folder, "load.inp"), "w") as f:
        f.write("\n".join(out + ["allsel"]) + "\n")
    return os.path.exists(os.path.join(folder, "wing.cdb"))


def main():
    skin = sys.argv[1] if len(sys.argv) > 1 else "0.5"
    factor = float(sys.argv[2]) if len(sys.argv) > 2 else 3
    w = tempfile.mkdtemp(prefix="wbbuck_")
    print(w, "cdb:", write_cdb("al" + skin, factor, w), flush=True)
    tag = "cfrp" if len(sys.argv) > 3 else "al"
    if tag == "cfrp":
        shutil.copy(sys.argv[3], os.path.join(w, "wing.cdb"))
    with open(os.path.join(w, "mech.py"), "w") as f:
        f.write(MECH)
    with open(os.path.join(w, "build.wbjn"), "w") as f:
        f.write(JOURNAL.replace("@W@", w).replace("@NAME@", "wing_buckling").replace("Al shell wing", "CFRP wing (ACP layup)" if tag == "cfrp" else "Al shell wing"))
    try:
        subprocess.run([RUNWB2, "-B", "-R", os.path.join(w, "build.wbjn")], cwd=w, timeout=1500,
                       stdout=open(os.path.join(w, "console.txt"), "w"), stderr=subprocess.STDOUT)
    except subprocess.TimeoutExpired:
        print("Workbench timed out")
    for n in ("console.txt", "wb.txt", "mech.txt"):
        p = os.path.join(w, n)
        print("---", n, "\n" + open(p).read() if os.path.exists(p) else "missing", flush=True)
    if os.path.exists(os.path.join(w, "buckling_mode1.png")):
        res, proj = os.path.join(REPO, "results", "buckling_" + tag), os.path.join(REPO, "ansys", "buckling_" + tag)
        os.makedirs(res, exist_ok=True)
        for n in os.listdir(w):
            if n.endswith(".png"):
                shutil.copy(os.path.join(w, n), res)
        shutil.copy(os.path.join(w, "mech.txt"), os.path.join(res, "values.txt"))
        shutil.rmtree(proj, ignore_errors=True)
        os.makedirs(proj)
        shutil.copy(os.path.join(w, "wing_buckling.wbpj"), proj)
        shutil.copytree(os.path.join(w, "wing_buckling_files"), os.path.join(proj, "wing_buckling_files"))
        shutil.copy(os.path.join(w, "wing.cdb"), proj)


if __name__ == "__main__":
    main()
