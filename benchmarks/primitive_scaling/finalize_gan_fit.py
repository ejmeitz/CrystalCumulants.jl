"""Record the validated GaN dataset in the benchmark plan and final summary."""
from pathlib import Path
import json
import hashlib
import tomllib

root = Path(__file__).resolve().parent
run = root / "runs/GaN_nonpolar_rc2max_rc3_4.0_rc4_3.4_s10"
dest = root / "data/generated/GaN_nonpolar"
validation = tomllib.loads((run / "validation.toml").read_text())
assert validation["passed"]
for folder in (run, dest):
    p = folder / "fit.toml"
    p.write_text(p.read_text().replace('status = "fit_completed_pending_validation"',
                                     'status = "validated_for_timing"'))
fit = tomllib.loads((run / "fit.toml").read_text())
hashes = {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
          for p in sorted(dest.iterdir()) if p.is_file() and p.name != "sha256.toml"}
(dest / "sha256.toml").write_text("\n".join(f'{json.dumps(k)} = {json.dumps(v)}' for k,v in hashes.items())+"\n")
planfile = root / "plan.json"
plan = json.loads(planfile.read_text())
for case in plan["cases"]:
    if case["name"] == "GaN_wurtzite":
        case.update(source="data/generated/GaN_nonpolar", status="IFC2_IFC3_IFC4_validated_for_timing",
                    n_ibz=validation["n_ibz"], full_mesh=[15,15,15])
planfile.write_text(json.dumps(plan,indent=2)+"\n")
summary = dict(fit=fit, validation=validation, files_sha256=hashes,
    force_fit_diagnostics=dict(rms_residual_eV_per_A=0.067274,
        component_std_residual_eV_per_A=0.038841,r_squared=0.996324,
        scope="TDEP reported fit diagnostics, not independent validation"),
    input_provenance="data/provenance.json",cutoff_geometry="preflight/gan_cutoff_geometry.json",
    raw_fit_log=str((run / "extract_forceconstants.log").relative_to(root)))
(root / "final/gan_fit_summary.json").write_text(json.dumps(summary,indent=2)+"\n")
print("GaN fit finalized: data/generated/GaN_nonpolar; final/gan_fit_summary.json")
