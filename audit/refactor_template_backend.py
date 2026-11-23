"""Reproducible extraction of the inspected campaign worker into a generic backend.

Run from the project root. Numerical geometry/QC functions are retained; all
campaign manifests, fixed paths, fixed MD dimensions and GPU-model restrictions
are removed. The generated modules are normal Python, not runtime source patches.
"""
from pathlib import Path
import re

root = Path(__file__).resolve().parents[1]
dest = root / "src/staplefold/backends"


def replace(text, before, after):
    if before not in text:
        raise RuntimeError("Missing refactor anchor: " + before[:100])
    return text.replace(before, after)


ref = (root / "audit/stapep_reference.py").read_text(encoding="utf-8")
ref = replace(ref, "ROOT=Path(__file__).resolve().parent\n", "")
ref = replace(ref, "def ensure_reference(case):", "def ensure_reference(case, directory, parameters, amberhome):")
ref = ref.replace("def ensure_reference", "def leap_path(path):\n value=str(path)\n assert not any(c in value for c in ['\\n','\\r','\"']), 'UNSUPPORTED_LEAP_PATH_CHARACTER'\n return '\"'+value+'\"'\n\ndef ensure_reference", 1)
ref = replace(ref, "d=ROOT/'references'/case['case_id'];d.mkdir(parents=True,exist_ok=True)", "d=Path(directory);parameters=Path(parameters);d.mkdir(parents=True,exist_ok=True)")
ref = ref.replace("ROOT/'parameters'/", "parameters/")
ref = ref.replace("ROOT/'parameters/frcmod.ORA_ORB'", "parameters/'frcmod.ORA_ORB'")
ref = ref.replace("str(parameters/", "leap_path(parameters/")
ref = replace(ref, "Path(os.environ['AMBERHOME'])", "Path(amberhome)")
ref = replace(ref, "assert abs(charge-case['expected_peptide_charge'])<.01,(charge,case['expected_peptide_charge'])", "assert abs(charge-round(charge))<.01, ('NONINTEGER_NET_CHARGE',charge)\n if 'expected_peptide_charge' in case:assert abs(charge-case['expected_peptide_charge'])<.01,(charge,case['expected_peptide_charge'])")
(dest / "reference.py").write_text(ref, encoding="utf-8")

t = (root / "audit/stapep_template_worker.py").read_text(encoding="utf-8")
t = t.split("if __name__=='__main__':")[0]
t = t[t.index("import argparse"):]
t = '"""Generic StaPep template backend, extracted from the audited MD/QC worker.\n\nSame geometry/closure algorithm; explicit settings and per-run paths.\n"""\n' + t
t = re.sub(r"HERE = .*?\nCSV_SHA = .*?\n", "", t, count=1, flags=re.S)
t = re.sub(r"def verify_bundle\(root\):.*?(?=def atomkey)", "", t, count=1, flags=re.S)
t = replace(t, "def rewrite_leap(text, case):", "def rewrite_leap(text, case, parameters, identity):")
t = replace(t, "dest=HERE/'parameters'/Path(filename).name", "dest=Path(parameters)/Path(filename).name")
t = replace(t, "output.append(cmd+' '+str(dest))", "output.append(cmd+' \\\"'+str(dest)+'\\\"')")
t = t.replace("    identity=read(HERE/'references'/case['case_id']/'identity.json')\n", "", 1)
t = replace(t, "def setup_esm(model_arg, out):", "def setup_esm(model_arg, out, device):")
t = replace(t, "assert torch.cuda.is_available(), 'ESMFOLD_CUDA_UNAVAILABLE'", "assert device!='cuda' or torch.cuda.is_available(), 'ESMFOLD_CUDA_UNAVAILABLE'")
# Never search implicit model IDs or download weights from a worker.
start = t.index("    if model_arg:\n", t.index("def setup_esm"))
end = t.index("    model=None; failures=[]", start)
t = t[:start] + "    assert model_arg and Path(model_arg).is_dir(), 'LOCAL_ESMFOLD_MODEL_DIRECTORY_REQUIRED'\n    candidates=[str(model_arg)]\n" + t[end:]
t = replace(t, "model=model.to('cuda').eval()", "model=model.to(device).eval()")

start, end = t.index("class ArrayReporter:"), t.index("def one(")
reporter = t[start:end]
reporter = replace(reporter, "def __init__(self,path,natoms,resume_step=0):", "def __init__(self,path,natoms,steps,interval,resume_step=0):\n        self.steps,self.interval=steps,interval")
reporter = reporter.replace("STEPS", "self.steps").replace("INTERVAL", "self.interval")
t = t[:start] + reporter + t[end:]
t = replace(t, "def one(case, root, out, model_arg):", "def generate(case, settings, out):")
start = t.index("    state={'case_id'", t.index("def generate("))
t = t[:start] + """    from .reference import ensure_reference
    from staplefold.io import object_hash
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    parameters=Path(settings['parameters_dir'])
    reference_dir=out/'reference'
    steps,interval=settings['steps'],settings['report_interval']
    frames=steps//interval;burn=frames//5
    platform_name=settings['platform']
    model_arg=settings.get('esmfold_model')
""" + t[start:]
t = t.replace("'manifest_sha256':digest(HERE/'manifest.json')", "'settings_sha256':object_hash(settings)")
t = replace(t, "        from reference import ensure_reference\n", "")
t = replace(t, "ensure_reference(case)", "ensure_reference(case,reference_dir,parameters,settings['amberhome'])")
t = t.replace("HERE/'references'/case['case_id']/", "reference_dir/")
start = t.index("        assert digest(case['source_peptide_topology'])")
end = t.index("        seed=", start)
t = t[:start] + "        state['stapep_module_sha256']=digest(md.__file__)\n" + t[end:]
t = replace(t, "seed=20261015+int(hashlib.sha256(case['case_id'].encode()).hexdigest()[:6],16)", "seed=settings['random_seed']")
t = t.replace("state['stage']='ESMFold'", "state['stage']=settings['initialization']+'_initialization'")
t = replace(t, "            esm,model=setup_esm(model_arg,out)", "            esm=model=None\n            if settings['initialization']=='esmfold':esm,model=setup_esm(model_arg,out,settings['esm_device'])")
t = t.replace("HERE/'parameters'/", "parameters/")
t = t.replace("HERE/'parameters/frcmod.ORA_ORB'", "parameters/'frcmod.ORA_ORB'")
t = replace(t, "method='alphafold',additional_residues=extra", "method='alphafold' if settings['initialization']=='esmfold' else None,additional_residues=extra")
t = replace(t, "generated.write_text(rewrite_leap(raw,case))", "generated.write_text(rewrite_leap(raw,case,parameters,read(reference_dir/'identity.json')))")
start = t.index("            modelpdb=build/'model.pdb'")
end = t.index("            state['stage']='Amber_topology'", start)
old = t[start:end]
# The identity rewrite only applies to the ESMFold PDB. Sequence LEaP input
# receives exact N/C terminal names from the independent reference builder.
old = old[:old.index("            # Release the sequence model")]
old = "            if settings['initialization']=='esmfold':\n" + "\n".join("    " + line for line in old.rstrip().splitlines()) + "\n                esm.predict_pdb=None\n                del model,pp;gc.collect()\n                if torch.cuda.is_available():torch.cuda.empty_cache()\n            else:\n                reference_leap=(reference_dir/'reference.leap').read_text()\n                reference_leap=reference_leap.replace('saveAmberParm pep pep_vac.prmtop pep_vac.inpcrd','saveAmberParm pep pep_vac.prmtop pep_vac.inpcrd\\nsavepdb pep pep_vac.pdb')\n                generated.write_text(reference_leap)\n"
t = t[:start] + old + t[end:]
t = t.replace("Path(os.environ['AMBERHOME'])", "Path(settings['amberhome'])")
t = t.replace("STEPS", "steps").replace("INTERVAL", "interval")
t = replace(t, "mm.Platform.getPlatformByName('CUDA')", "mm.Platform.getPlatformByName(platform_name)")
t = t.replace("{'Precision':'double','DeviceIndex':'0'}", "platform_properties(platform_name)")
t = replace(t, "guided_positions(sys.modules[__name__],top,engine.system,spec,remap,out)", "guided_positions(sys.modules[__name__],top,engine.system,spec,remap,out,platform_name)")
t = replace(t, "ArrayReporter(out,len(top.atoms),resume_step)", "ArrayReporter(out,len(top.atoms),steps,interval,resume_step)")
t = replace(t, "trajectory.shape==(5000,len(top.atoms),3)", "trajectory.shape==(frames,len(top.atoms),3)")
t = replace(t, "len(energies)==5000", "len(energies)==frames")
t = t.replace("'frames':5000", "'frames':frames").replace("'saved_frames':5000", "'saved_frames':frames").replace("frames=5000", "frames=frames")
t = t.replace("'precision':'double'", "'precision':'double' if platform_name=='CUDA' else 'platform_default','platform':platform_name,'initialization':settings['initialization']")
t = t.replace("remarks=f'REMARK 950 COMPUTED STAPEP TEMPLATE; SEQUENCE-BASED ESMFOLD INITIALIZATION", "remarks=f'REMARK 950 COMPUTED STAPEP TEMPLATE; {settings[\"initialization\"].upper()} INITIALIZATION")
t = replace(t, "temporal_qc(xyz,spec,out)", "temporal_qc(xyz,spec,out,burn)")
t = replace(t, "start=1000)", "start=burn)")
t = replace(t, "target=root/'templates'/(case['case_id']+'.pdb')", "target=out/'template.pdb'")
t = replace(t, "        print('TEMPLATE_GENERATED_QC_PASS',case['case_id'],str(target),flush=True)", "        print('TEMPLATE_GENERATED_QC_PASS',case['case_id'],str(target),flush=True)\n        return target")
t = replace(t, "def guided_positions(m,top,system,spec,remap,out):", "def guided_positions(m,top,system,spec,remap,out,platform_name):")
t = replace(t, "def temporal_qc(x,spec,out):", "def temporal_qc(x,spec,out,burn):")
t = replace(t, "[('all',0),('postburn',1000)]", "[('all',0),('postburn',burn)]")
t += "\n\ndef platform_properties(name):\n    return {'Precision':'double','DeviceIndex':'0'} if name=='CUDA' else {}\n"
if any(word in t for word in ("HERE", "STEPS", "INTERVAL", "manifest.json", "6248", "20261015")):
    raise RuntimeError("Campaign-specific token remains: " + repr([line for line in t.splitlines() if any(w in line for w in ("HERE", "STEPS", "INTERVAL", "manifest.json", "6248", "20261015"))]))
(dest / "template.py").write_text(t, encoding="utf-8")
print("GENERIC_TEMPLATE_BACKEND_EXTRACTED")
