"""Download inputs (resumable, parallel, progress): MHLW 医療情報ネット open data (4 snapshots, hospitals+clinics,
facility+hours files) and e-Stat 2020 census 500 m mesh population (T001142) for all first-level meshes."""
import os, sys, subprocess, concurrent.futures as cf
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, "raw"); os.makedirs(RAW, exist_ok=True)
DATES = ["20241201", "20250601", "20251201", "20260601"]
KINDS = ["01-1_hospital_facility_info", "01-2_hospital_speciality_hours", "02-1_clinic_facility_info", "02-2_clinic_speciality_hours"]
def navii(kind, d):
    ext = ".csv.zip" if d == "20260601" else ".zip"
    return f"https://www.mhlw.go.jp/content/11121000/{kind}_{d}{ext}", os.path.join(RAW, "navii", f"{kind}_{d}.zip")
# first-level mesh codes covering Japan (lat 20-46N, lon 122-154E); non-existent codes return no file and are skipped
MESH1 = [f"{a}{b}" for a in range(30, 69) for b in range(22, 54)]
def mesh(code):
    return (f"https://www.e-stat.go.jp/gis/statmap-search/data?statsId=T001142&code={code}&downloadType=2",
            os.path.join(RAW, "mesh", f"T001142_{code}.zip"))
def get(job):
    url, dest = job
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    if os.path.exists(dest) or os.path.exists(dest + ".none"): return dest
    r = subprocess.run(["curl", "-s", "-m", "600", "-o", dest + ".part", "-w", "%{http_code} %{size_download}", url], capture_output=True, text=True)
    code, size = r.stdout.split()
    if code == "200" and int(size) > 200 and open(dest + ".part", "rb").read(2) == b"PK":
        os.replace(dest + ".part", dest)
    else:
        open(dest + ".none", "w").write(r.stdout); os.remove(dest + ".part")
    return dest
if __name__ == "__main__":
    jobs = [navii(k, d) for k in KINDS for d in DATES] + [mesh(c) for c in MESH1]
    with cf.ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 4) as ex:
        for i, f in enumerate(ex.map(get, jobs), 1):
            if i % 50 == 0 or i == len(jobs): print(f"[{i}/{len(jobs)}]", flush=True)
