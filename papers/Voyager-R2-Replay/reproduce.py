"""Offline reproducibility driver. Original data and outcomes are never overwritten.
Run from a release with the Python interpreter containing the dependencies.
For separate installation and source calculations see REPRODUCE.md.
"""
from pathlib import Path
import argparse, hashlib, shutil, subprocess, sys, os, json, tempfile, time

BASE = Path(__file__).resolve().parent
PLANS = {
    "identity": ["record_cards", "regional_returns --demo",
                 "regional_returns --input results/replay/G2_binary.npz",
                 "regional_returns --input results/replay/G4_binary.npz", "pooled_integer"],
    "scores": ["score_replay"],
    "bounds": ["ladder", "ladder_cert", "tag_boundary", "occupancy_check"],
    "graphs": ["exchange", "proof4", "rational_tracer", "shared_construct", "cohort predict",
               "cohort test", "feasible predict", "feasible test", "open_patch", "local_exact"],
    "controls": ["parity", "calibrate", "echo_lab", "preparation", "forecast", "metadata", "rest2_control"],
    "figures": ["paper_figures", "supp_figures"],
    "pulse": ["tricolor", "gridlaw", "finite_bath", "mixed_four", "rebin4", "pulse_mc", "sparse_score"],
    "intervals": ["clock_mixing", "heterogeneous"],
    "repeat": ["pivot", "pivot_extra", "restarts", "adaptive"],
    "crossings": ["restore_exact", "restore_fft", "restore_mc", "restore_modes", "mark_exact", "spectrum_check"],
    "geometry": ["singular_test", "keep_one"],
    "gates": ["gate_checks", "routed", "agreement_replay"],
    "orbits": ["assignment_exact", "orbit_power", "orbit_analysis --test", "orbit_analysis", "orbit_figures"],
    "warm": ["temper_analysis --test", "temper_analysis"],
    "ranks": ["rank_analysis --test","rank_cross --test","rank_analysis","rank_sensitivity","rank_cross","rank_geometry","rank_independent","rank_twins"],
    "rankplot":["rank_plots"],
    "disjoint":["disjoint"],
    "step":["step_score","step_plots","step_independent"],
    "duo":["duo_info","duo_score","duo_audit","duo_plot"],
    "footprint":["footprint","foot_plot"],
    "public":["public_stats","public_score pilot","public_score reserved","public_plot"],
    "aperture":["aperture --check","panel_score","panel_plot"],
    "overlap":["overlap_identity"],
    "address":["address_test first","address_test last","address_plot"],
    "twin": ["twin", "twin_figures"],
    "tuned": ["tuned_moments", "tuned_rivals", "tuned_orthogonal", "tuned_marks", "two_cells"],
    "near": ["near_law"],
    "boundary": ["boundary", "census_bounds", "boundary --compare"],
    "echo": ["echo_core","echo_audit","echo_pin","ferrers_dev","echo_score"],
    "clock": ["clock_bound"],
    "clockplot":["clock_plot"],
    "photo":["photo_audit","photo_lattice","photo_small","photo_grid","photo_score"],
    "cubic":["cubic_grid","cubic_operator","cubic_peak","cubic_score"],
    "trimer":["trimer_exact","trimer_grid","trimer_score"],
    "palette":["palette_design","palette_score"],
    "rare":["rare_design","rare_score","rare_cross"],
    "stress":["stress_design","stress_score --test","stress_score","stress_spill"],
    "front": ["front"],
    "returnplot":["return_plots"],
    "timingplot":["timing_figures"],
    "colorplot":["color_plots"],
    "split": ["split_coeff","split_identity","split_law","split_marks","split_marks --summary"],
    "fixed": ["fixed 6 1", "fixed 57 1"],
    "finite": ["finite_decision"],
    "tuneplot": ["tuned_figures"],
    "mixfig": ["mixing_figures", "assay_figures"],
}
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("modes", nargs="*", default=["identity"], help="all or any of " + " ".join(PLANS))
    args = ap.parse_args()
    modes = list(PLANS) if args.modes == ["all"] else args.modes
    if len(set(modes)) != len(modes) or any(m not in PLANS for m in modes):
        ap.error("give all by itself, or a list of different modes")
    if sys.flags.optimize:
        ap.error("enable Python assertions")
    build = BASE / "build"
    build.mkdir(exist_ok=True)
    target = Path(tempfile.mkdtemp(prefix="offline-", dir=build))
    print("Replay directory", target, flush=True)
    for name in ("data","checks","results","figures","logs","mpl","build"):
        (target/name).mkdir()
    for name in ("code","protocol"):
        shutil.copytree(BASE/name, target/name, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    env = os.environ.copy()
    for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS"):
        env[v] = "1"
    env["MPLCONFIGDIR"] = str(target/"mpl")
    env["PYTHONHASHSEED"] = "0"
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    inputs = set()
    def stage(name):
        p = target/name
        if not p.exists():
            p.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(BASE/name,p)
            inputs.add(name)
    def subdirs(*names):
        for name in names:
            for p in sorted((BASE/"results"/name).rglob("*")):
                if p.is_file() and not p.name.startswith("."):
                    stage(str(p.relative_to(BASE)))
    runs=[]
    for m in modes:
        if m in ("identity","figures"):
            for g in (2,4):
                stage("results/replay/G%d_binary.npz"%g)
                stage("results/depth/G%d_stat.npz"%g)
                stage("results/depth/G%d_limits.csv"%g)
        if m == "orbits":
            for source in ("early","long"):
                stage(f"results/orbits/{source}.npz")
        if m in ("warm","ranks"):
            for source in ("04685","056"):
                d="replication" if m=="warm" else "ranks"
                stage(f"results/{d}/T{source}.npz")
        if m == "duo":
            for key in ("tables.npz",):stage("results/duo/"+key)
            stage("results/duo_dev/start.csv")
            stage("checks/G10_names.json")
        if m == "step":
            for key in ("T04685.npz","T056.npz","panel.csv","inherited.csv"):
                stage("results/step/"+key)
        if m == "footprint":
            for key in ("ranks/T04685.npz","ranks/T056.npz","reserved/T044.npz","reserved/T056.npz","disjoint/summary.json","crosspairs/decision.json","reserved/inference.json"):
                stage("results/"+key)
        if m == "disjoint":
            for key in ("crosspairs/decomposition.csv","crosspairs/paired.csv","crosspairs/decision.json","ranks/T04685.npz","ranks/T056.npz"):
                stage("results/"+key)
        if m in ("aperture","address") and not (target/"build/aperture.so").exists():
            subprocess.run([os.environ.get("CXX","c++"),"-std=c++17","-O3","-ffp-contract=off","-fPIC","-shared",
                "code/aperture.cpp","-o","build/aperture.so"],cwd=target,env=env,check=True)
        if m=="address":
            for t in ("044","056"):
                for part in ("first","last"):
                    stage(f"results/address/T{t}_{part}.npz")
            for key in ("risk","population"):
                stage(f"results/aperture/{key}.csv")
        if m=="aperture":
            for source in ("04685","056"):
                stage(f"results/ranks/T{source}.npz")
        if m=="public":
            stage("results/KA/inputs_G1.json")
            for arm in ["pilot","reserved"]:
                for source in ("044","056"):
                    stage(f"results/{arm}/T{source}.npz")
        if m == "rankplot":
            for key in ("crosspairs/decision.json","crosspairs/summary.csv","ranks/summary.csv"):
                stage("results/"+key)
        if m == "gates":
            for g in (2,4):
                stage("results/replay/G%d_binary.npz"%g)
                stage("results/depth/G%d_stat.npz"%g)
        if m in ("near","tuned"):
            subprocess.run([os.environ.get("CXX","c++"),"-std=c++17","-O3","-fPIC","-ffp-contract=off",
                "-shared","code/near_kernel.cpp","-o","build/near.so"],cwd=target,env=env,check=True)
        if m in ("crossings","near","tuned"):
            subprocess.run([os.environ.get("CXX","c++"),"-std=c++17","-O3","-fPIC","-ffp-contract=off",
                "-shared","code/restore_kernel.cpp","-o","build/restore.so"],cwd=target,env=env,check=True)
        if m == "boundary":
            for key in ("marks.csv","near.csv"):stage("results/tuned/"+key)
        if m == "clockplot":
            for key in ("clock_cost.csv","split_cross.csv"):
                stage("results/tuned/"+key)
        if m == "clock":
            stage("results/tuned/finite_decisions.json")
            subprocess.run([os.environ.get("CXX","c++"),"-std=c++20","-O3","code/clock_dp.cpp","-o","build/clock_dp"],cwd=target,env=env,check=True)
        if m in ("photo","cubic","trimer","palette","rare","stress"):
            if m in ("rare","stress"):
                stage(f"audit/{m}_pre.sha256")
            subprocess.run([os.environ.get("CXX","c++"),"-std=c++20","-O3","-pthread",
                "code/"+m+".cpp","-o","build/"+m],cwd=target,env=env,check=True)
        if m == "returnplot":
            stage("results/echo/sweep.csv")
            stage("results/photo/thin.csv")
        if m == "timingplot":
            for key in ("contrasts.csv","peak.json"):
                stage("results/cubic/"+key)
        if m == "colorplot":
            for key in ("rare/confusion.csv","rare/crossed.csv","trimer/moments_mc.csv","stress/scores.csv"):
                stage("results/"+key)
        if m == "echo":
            subprocess.run([os.environ.get("CXX","c++"),"-std=c++20","-O3","code/echo.cpp","-o","build/echo"],cwd=target,env=env,check=True)
        if m == "split":
            subprocess.run([os.environ.get("CXX","c++"),"-std=c++20","-O3","code/split.cpp","-o","build/split"],cwd=target,env=env,check=True)
        if m == "fixed":
            subprocess.run([os.environ.get("CXX","c++"),"-std=c++20","-pthread","-O3",
                "code/fixed.cpp","-o","build/fixed"],cwd=target,env=env,check=True)
        if m in ("finite","clock"):
            if m=="finite":stage("results/tuned/launches.csv")
            subprocess.run([os.environ.get("CXX","c++"),"-std=c++20","-O3","-fPIC","-shared",
                "code/square.cpp","-o","build/square.so"],cwd=target,env=env,check=True)
        if m == "tuneplot":
            for key in ("marks.csv","residuals.csv","boundary_compare.csv","finite_intervals.csv"):
                stage("results/tuned/"+key)
        if m == "geometry":
            stage("results/flow/marked.csv")
        if m == "mixfig":
            subdirs("channels","mixclock","flow","repeats","singular")
        if m == "scores":
            subdirs("depth", "KA", "colors", "summary")
        if m == "figures":
            subdirs("ladder", "summary", "exploratory")
            stage("results/replay/first_pair.csv")
            stage("results/replay/scales.csv")
            stage("checks/pooled_exact.json")
        if m == "controls":
            stage("data/rest2.npz")
        for task in PLANS[m]:
            label = task.replace(" ","_").replace("/","_")
            if task==m+"_score" and m in ("photo","cubic","trimer","palette","rare","stress"):
                cmd=["build/"+m] + (["2"] if m=="cubic" else [])
                path=target/"build"/(("" if m=="photo" else m+"_")+"paths.bin")
                print("Simulating",m,flush=True)
                start=time.monotonic()
                with (target/"results"/m/"paths.in").open() as src,path.open("wb") as dst:
                    subprocess.run(cmd,cwd=target,env=env,stdin=src,stdout=dst,check=True)
                runs.append({"task":m+"/simulate","seconds":round(time.monotonic()-start,3)})
            if task=="echo_score":
                d=target/"results"/"echo"
                with (d/"samples.in").open() as src,(d/"sequences.csv").open("w") as dst:
                    subprocess.run(["build/echo"],cwd=target,env=env,stdin=src,stdout=dst,check=True)
            exe,*argv = task.split()
            start=time.monotonic()
            msg = "%s/%s"%(m,task)
            print("Running",msg,flush=True)
            with (target/"logs"/(label+".txt")).open("w") as f:
                ret = subprocess.run([sys.executable,"-u","code/"+exe+".py",*argv],
                                     cwd=target, stdout=f, stderr=subprocess.STDOUT,env=env)
            if ret.returncode:
                print((target/"logs"/(label+".txt")).read_text()[-1500:])
                ret.check_returncode()
            runs.append({"task":msg,"seconds":round(time.monotonic()-start,3)})
    comp = {"identical":[], "different":[], "new":[]}
    for folder in ("checks","results","figures"):
        for p in sorted((target/folder).rglob("*")):
            if not p.is_file(): continue
            key = str(p.relative_to(target))
            if key in inputs: continue
            old = BASE/key
            outcome = "new" if not old.is_file() else "identical" if digest(old)==digest(p) else "different"
            comp[outcome].append(key)
    record = {"python":sys.version, "tasks":runs,"inputs":sorted(inputs),"comparison":comp}
    (target/"report.json").write_text(json.dumps(record,indent=2)+"\n")
    print("Byte comparison", {k:len(v) for k,v in comp.items()})
    if comp["different"]:
        print("Check numerics separately. Different byte strings",comp["different"])
    if comp["new"]: print("Fresh outputs",comp["new"])
    print("Report",target/"report.json")
if __name__ == "__main__":
    main()
