
#!/usr/bin/env python3
"""Calder-aware BOMD restart validator. Copies into each run directory.

Completion requires common timesteps in all four trajectory files. Automatic
restart only for incomplete trajectories following completed/timeout/OOM jobs.
"""
import json
import os
import re
import shlex
import subprocess
import sys
from pathlib import Path

RUN = Path(__file__).resolve().parent
INPUTS = RUN/'inputs.json'
PARTITION = 'calder-cpu-turin'
QOS = 'funded_qos'
QC = Path('/scratch-calder/users')/os.environ['USER']/'software/qchem-6.0.2'
PYTHON = Path.home()/'.conda/envs/plasma/bin/python'
FILES = ('xyz.all', 'momenta.all', 'forces.all', 'time.all')
TIMESTEP = re.compile(r'^\s*(?:\*\*)?\s*Timestep:\s*(-?\d+(?:\.\d+)?)\s*$')

def q(x):
    return shlex.quote(str(x))

def get_code():
    """Use explicitly saved path, not an ambiguous home-directory search."""
    path_file = RUN/'calder_code_path.txt'
    if path_file.exists():
        code = Path(path_file.read_text().strip())
        if (code/'main.py').is_file():
            return code
    for root in (Path.home()/'PlasmaDissociation-python_updated', RUN.parent):
        if (root/'code/main.py').is_file():
            return root/'code'
    raise RuntimeError('Cannot locate code/main.py. Set calder_code_path.txt in run directory.')

def timepoints(path):
    if not path.is_file():
        return set()
    found = set()
    with path.open(errors='replace') as f:
        for line in f:
            m = TIMESTEP.match(line)
            if m:
                found.add(float(m.group(1)))
    return found

def common_time(rep):
    series = [timepoints(rep/'output'/name) for name in FILES]
    if not all(series):
        return None
    both = set.intersection(*series)
    return max(both) if both else None

def previous_states(jobid):
    if not jobid:
        raise RuntimeError('PREVIOUS_PLASMA_JOB_ID is missing; refusing automatic restart')
    out = subprocess.check_output(['sacct','-n','-P','-X','-j',jobid,'--array',
                                   '--format=JobIDRaw,State'],text=True)
    states=[]
    for line in out.splitlines():
        fields=line.split('|')
        if len(fields)<2:
            continue
        job, state=fields[:2]
        if re.match(r'^\d+_\d+$',job.strip()):
            states.append(state.strip().split('+')[0].split()[0])
    if not states:
        raise RuntimeError('No Slurm array-task accounting records found; not restarting blindly')
    print('Previous array states:',states,flush=True)
    if any(x.startswith('CANCELLED') for x in states):
        raise RuntimeError('Previous array was cancelled; stopping restart chain')
    if any(x in ('FAILED','BOOT_FAIL','DEADLINE') for x in states):
        raise RuntimeError('Previous array failed; stopping restart chain')
    allowed={'COMPLETED','TIMEOUT','OUT_OF_MEMORY','NODE_FAIL','PREEMPTED'}
    unknown=set(states)-allowed
    if unknown:
        raise RuntimeError(f'Unexpected previous array states {unknown}; stopping restart chain')
    return states

def header(name, cfg, out, err, array=None):
    h=cfg['HPC']
    lines=['#!/bin/bash',
        '#SBATCH --job-name='+name,
        '#SBATCH --partition='+PARTITION,
        '#SBATCH --account='+str(h.get('account','chmdsh_project')),
        '#SBATCH --qos='+QOS,
        '#SBATCH --nodes=1', '#SBATCH --ntasks=1',
        '#SBATCH --cpus-per-task='+str(h['cores']),
        '#SBATCH --mem='+str(h['memory'])+'G',
        '#SBATCH --time='+str(h['hours'])+':00:00',
        '#SBATCH --output='+str(out),
        '#SBATCH --error='+str(err)]
    if array:
        lines.append('#SBATCH --array='+array)
    return '\n'.join(lines)+'\n\n'

def write(path, data):
    path.write_text(data)
    path.chmod(0o755)

def submit(args):
    print('Submitting:', ' '.join(map(str,args)),flush=True)
    return subprocess.check_output(args,text=True).strip().split(';')[0]

def main():
    with INPUTS.open() as f:
        cfg=json.load(f)
    states=previous_states(os.environ.get('PREVIOUS_PLASMA_JOB_ID'))
    target=float(cfg['Propagation']['Tot_timesteps'])*float(cfg['Propagation']['Timestep'])
    repeats=int(cfg['HPC']['repeats'])
    pending=[]
    for i in range(1,repeats+1):
        rep=RUN/'repetitions'/f'rep-{i}'
        last=common_time(rep)
        print(f'Repetition {i}: latest common timestep {last}, target {target}',flush=True)
        if last is None or last+1e-8 < target:
            pending.append(i)
    if not pending:
        print('ALL TRAJECTORIES COMPLETE. No restart needed.',flush=True)
        return
    code=get_code()
    print('Incomplete repetitions:',pending,flush=True)
    jid=os.environ.get('SLURM_JOB_ID','manual')
    name=str(cfg['HPC']['Runfolder'])
    restart=RUN/f'Plasma_{name}_restart_{jid}.sh'
    array=','.join(map(str,pending))
    content=header('Plasma_'+name+'_restart',cfg,
                   RUN/'logs/restart_%A_%a.out',RUN/'logs/restart_%A_%a.err',array)
    content+='''set -euo pipefail
'''
    content+=f'export QC={q(QC)}\nexport QCHEM_HOME="$QC"\n'
    content+='''export QCAUX="$QC/qcaux"
export QCPROG="$QC/exe/qcprog.exe"
export QCPROG_S="$QC/exe/qcprog.exe_s"
export PATH="$QC/bin:$QC/exe:$PATH"
export LM_LICENSE_FILE="27000@uol-lnx-lic01.leeds.ac.uk"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
if type module >/dev/null 2>&1; then
    module load calder/cpu
    module load miniforge3/26.1.1-3
fi
if command -v conda >/dev/null 2>&1; then
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate plasma
fi
'''
    content+=f'PYTHON={q(PYTHON)}\n'
    content+='''"$PYTHON" -c 'import pyqchem; print("PyQChem import successful")'
test -x "$QCPROG"
'''
    content+=f'export PLASMA_INPUTS={q(RUN/"inputs.json")}\n'
    content+=f'REP_DIR={q(RUN/"repetitions")}/rep-${{SLURM_ARRAY_TASK_ID}}\n'
    content+='export QCSCRATCH="$REP_DIR/tmp"\nmkdir -p "$QCSCRATCH"\ncd "$REP_DIR"\n'
    content+=f'exec "$PYTHON" {q(code/"main.py")}\n'
    write(restart,content)
    restart_id=submit(['sbatch','--parsable',str(restart)])
    validator=RUN/'restart_validation_job.sh'
    if not validator.is_file():
        raise RuntimeError('Missing restart_validation_job.sh')
    val_id=submit(['sbatch','--parsable',
                   '--export=ALL,PREVIOUS_PLASMA_JOB_ID='+restart_id,
                   '--dependency=afterany:'+restart_id,str(validator)])
    print('Restart array:',restart_id,'Next validator:',val_id,flush=True)

if __name__=='__main__':
    try:
        main()
    except Exception as exc:
        print('VALIDATION STOPPED:',exc,file=sys.stderr,flush=True)
        sys.exit(1)

