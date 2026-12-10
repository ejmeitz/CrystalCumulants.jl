"""Stage existing IFC references and pinned GaN tutorial data on gpu02."""
from pathlib import Path
import hashlib
import json
import urllib.request

ROOT = Path(__file__).resolve().parent
COMMIT = "d627fc6635785a7ac028cb837b5fb280ca70f1b9"
BASE = f"https://raw.githubusercontent.com/tdep-developers/tdep-tutorials/{COMMIT}/"
FIXTURES = Path("/home/emeitz/repos/kaldo/kaldo/tests/cumulant_fixtures")

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    for sub in ("data/existing", "data/external/GaN/raw", "data/external/GaN/reference",
                "data/generated", "julia", "vendor", "logs", "runs", "final"):
        (ROOT / sub).mkdir(parents=True, exist_ok=True)
    sources = []
    for name, relative in (("LJ_Argon_80K", "LJ/Argon_80K_4UC"),
                           ("LJ_Neon_14K", "LJ/Neon_14K_4UC"),
                           ("SW_Silicon_1600K", "SW/1600K_3UC")):
        source = FIXTURES / relative
        if not source.is_dir():
            raise FileNotFoundError(source)
        link = ROOT / "data/existing" / name
        if link.is_symlink():
            assert link.resolve() == source.resolve(), f"Unexpected existing link: {link}"
        elif link.exists():
            raise FileExistsError(link)
        else:
            link.symlink_to(source, target_is_directory=True)
        files = {p.name: {"bytes": p.stat().st_size, "sha256": digest(p)}
                 for p in sorted(source.glob("infile.*")) if p.is_file()}
        sources.append({"name": name, "mode": "existing_dataset_symlink",
                        "source": str(source), "local": str(link.relative_to(ROOT)), "files": files})
    downloads = []
    for filename in ("infile.ucposcar", "infile.ssposcar", "infile.meta", "infile.positions",
                     "infile.forces", "infile.stat", "infile.lotosplitting"):
        downloads.append(("01_basics/GaN_infiles/" + filename, "data/external/GaN/raw/" + filename))
    for filename in ("infile.ucposcar", "infile.forceconstant", "infile.forceconstant_thirdorder"):
        downloads.append(("07_Raman/example_GaN/.assets/" + filename,
                          "data/external/GaN/reference/" + filename))
    downloads += [("LICENSE", "data/external/LICENSE.tdep-tutorials"),
                  ("01_basics/README.md", "data/external/GaN/tutorial_basics.md")]
    for remote, local in downloads:
        target = ROOT / local
        url = BASE + remote
        if not target.exists():
            partial = target.with_suffix(target.suffix + ".part")
            urllib.request.urlretrieve(url, partial)
            partial.replace(target)
        expected_file = ROOT / "source_versions.json"
        if expected_file.exists():
            expected = {x["path"]: x for x in json.loads(expected_file.read_text())["tutorial_files"]}
            if remote in expected:
                data = target.read_bytes()
                blob = hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest()
                assert blob == expected[remote]["git_blob_sha1"], f"Source hash mismatch: {remote}"
        sources.append({"mode": "download", "commit": COMMIT, "url": url,
                        "local": local, "bytes": target.stat().st_size, "sha256": digest(target)})
        print(f"Staged {local}: {target.stat().st_size} bytes", flush=True)
    (ROOT / "data/provenance.json").write_text(json.dumps(sources, indent=2) + "\n")
    cases = [
        dict(name="LJ_Ar_primitive", atoms=1, primitive_atoms=1, source="data/existing/LJ_Argon_80K", status="IFC2_IFC3_IFC4_available"),
        dict(name="SW_Si_primitive", atoms=2, primitive_atoms=2, source="data/existing/SW_Silicon_1600K", status="IFC2_IFC3_IFC4_available"),
        dict(name="LJ_Ar_conventional", atoms=4, primitive_atoms=1, source="data/existing/LJ_Argon_80K", status="periodic_IFC_remapping_pending"),
        dict(name="GaN_wurtzite", atoms=4, primitive_atoms=4, source="data/external/GaN/raw", status="nonpolar_IFC2_IFC3_IFC4_fit_pending"),
        dict(name="SW_Si_conventional", atoms=8, primitive_atoms=2, source="data/existing/SW_Silicon_1600K", status="periodic_IFC_remapping_pending"),
    ]
    plan = dict(full_mesh=[15, 15, 15], ordinate="raw elapsed wall time in seconds",
                abscissa="atoms in computational cell", color="measured N_IBZ",
                normalize_times=False, graphene=False, polar_corrections=False,
                timings="separate F1 and F2 calls; current kernels also evaluate S and Cv",
                exclude_from_timing=["JIT compilation", "IFC fitting", "file loading"],
                cases=cases, optional_dataset="data/existing/LJ_Neon_14K")
    plan_path = ROOT / "plan.json"
    if plan_path.exists():
        previous = {case["name"]: case for case in json.loads(plan_path.read_text())["cases"]}
        for case in plan["cases"]:
            if "validated" in previous.get(case["name"], {}).get("status", ""):
                case.update(previous[case["name"]])
    plan_path.write_text(json.dumps(plan, indent=2) + "\n")

if __name__ == "__main__":
    main()
