
#!/usr/bin/env python3
"""Calder CPU Q-Chem BOMD launcher for PlasmaDissociation-python_updated.

Run through run/launch_calder.sh. Does not alter the Aire launcher.
"""
import json
import os
import re
import shlex
import shutil
import socket
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
CODE = ROOT / 'code'
INPUT = HERE / 'inputs.json'
SCRATCH = Path('/scratch-calder/users') / os.environ['USER']
QC = SCRATCH / 'software/qchem-6.0.2'
PYTHON = Path.home() / '.conda/envs/plasma/bin/python'
PARTITION = 'calder-cpu-turin'
ACCOUNT_DEFAULT = 'chmdsh_project'
QOS = 'funded_qos'

def q(value):
    return shlex.quote(str(value))

def run(cmd):
    print('+', ' '.join(map(str, cmd)), flush=True)
    return subprocess.check_output(cmd, text=True).strip().split(';')[0]

def submit(script, dependency=None, export=None):
    cmd = ['sbatch', '--parsable']
    if dependency:
        cmd.append('--dependency=' + dependency)
    if export:
        cmd.append('--export=' + export)
    cmd.append(str(script))
    return run(cmd)

def slurm_header(name, account, cpus, memory, hours, out, err, array=None):
    lines = [
        '#!/bin/bash',
        '#SBATCH --job-name=' + name,
        '#SBATCH --partition=' + PARTITION,
        '#SBATCH --account=' + account,
        '#SBATCH --qos=' + QOS,
        '#SBATCH --nodes=1',
        '#SBATCH --ntasks=1',
        '#SBATCH --cpus-per-task=' + str(cpus),
        '#SBATCH --mem=' + str(memory) + 'G',
        '#SBATCH --time=' + str(hours) + ':00:00',
        '#SBATCH --output=' + str(out),
        '#SBATCH --error=' + str(err),
    ]
    if array:
        lines.append('#SBATCH --array=' + str(array))
    return '\n'.join(lines) + '\n\n'

def environment():
    """Called inside each Slurm job; no reliance on login-shell activation."""
    return f'''set -euo pipefail
export QC={q(QC)}
export QCHEM_HOME="$QC"
export QCAUX="$QC/qcaux"
export QCPROG="$QC/exe/qcprog.exe"
export QCPROG_S="$QC/exe/qcprog.exe_s"
export PATH="$QC/bin:$QC/exe:$PATH"
export LM_LICENSE_FILE="27000@uol-lnx-lic01.leeds.ac.uk"
export OMP_NUM_THREADS="${{SLURM_CPUS_PER_TASK:-1}}"
# Activate the existing plasma Conda environment automatically.
if type module >/dev/null 2>&1; then
    module load calder/cpu
    module load miniforge3/26.1.1-3
fi
if command -v conda >/dev/null 2>&1; then
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate plasma
fi
PYTHON={q(PYTHON)}
"$PYTHON" -c 'import pyqchem; print("PyQChem import successful")'
test -x "$QC/bin/qchem"
test -x "$QCPROG"
echo "Node: $(hostname); Q-Chem: $(command -v qchem); Python: $PYTHON"
'''

def write(path, contents):
    path.write_text(contents)
    path.chmod(0o755)


def main():
    if 'calder' not in socket.gethostname().lower():
        sys.exit('This launcher must be run from Calder (hostname does not contain calder).')
    for p in (INPUT, CODE/'setup.py', CODE/'main.py', HERE/'restart_validation_calder.py', PYTHON, QC/'bin/qchem', QC/'exe/qcprog.exe'):
        if not p.exists():
            sys.exit(f'Missing required file: {p}')
    with INPUT.open() as f:
        cfg = json.load(f)
    hpc = cfg['HPC']
    name = str(hpc['Runfolder'])
    if not re.fullmatch(r'[A-Za-z0-9_.-]+', name) or name in ('.', '..'):
        sys.exit('Runfolder must contain only letters, digits, underscore, dot or hyphen.')
    repeats, cores, hours, memory = (int(hpc[k]) for k in ('repeats','cores','hours','memory'))
    account = str(hpc.get('account', ACCOUNT_DEFAULT))
    if not all(x > 0 for x in (repeats, cores, hours, memory)):
        sys.exit('Repeats, cores, hours and memory must be positive.')
    if cfg['Elec_structure']['method'] != 'QChem':
        sys.exit('This Calder launcher supports QChem BOMD only.')
    geom_mode = cfg['Molecule_data']['Geom_flg']
    if geom_mode not in ('Initial', 'PubChem', 'Full'):
        sys.exit('Unknown Geom_flg: ' + str(geom_mode))
    if not os.access(PYTHON, os.X_OK):
        sys.exit(f'Python not executable: {PYTHON}')
    scratch = SCRATCH.resolve()
    scratch.mkdir(parents=True, exist_ok=True)
    run_dir = scratch / name
    if run_dir.exists():
        sys.exit(f'Run directory already exists; refusing to delete or overwrite: {run_dir}. Change HPC.Runfolder.')
    # Validate source files BEFORE creating run directory.
    molecule = str(cfg['Molecule_data']['Molecule'])
    if geom_mode == 'Initial' and not (ROOT/'Initial_Geometry'/f'{molecule}.txt').is_file():
        sys.exit('Initial geometry file missing.')
    if geom_mode == 'Full':
        base = ROOT / molecule
        if not (base/'bondarr.txt').is_file():
            sys.exit('Full-geometry bondarr.txt missing.')
        first = int(cfg['Molecule_data']['Geom_file_start'])
        for i in range(repeats):
            if not (base/'Geom'/f'Geometry.{first+i}').is_file():
                sys.exit(f'Missing Geometry.{first+i}')
    for rel in ('results/bonds', 'results/specifics', 'results/graphs', 'repetitions', 'setup/tmp', 'logs'):
        (run_dir/rel).mkdir(parents=True, exist_ok=True)
    shutil.copy2(INPUT, run_dir/'inputs.json')
    shutil.copy2(HERE/'restart_validation_calder.py', run_dir/'restart_validation_calder.py')
    (run_dir/'calder_code_path.txt').write_text(str(CODE.resolve()) + '\n')
    if geom_mode == 'Initial':
        shutil.copy2(ROOT/'Initial_Geometry'/f'{molecule}.txt', run_dir/'setup/initial_guess.txt')
    if geom_mode == 'Full':
        shutil.copy2(ROOT/molecule/'bondarr.txt', run_dir/'results/bondarr.txt')
    (run_dir/'results/bonds/allbonds.out').touch()
    for i in range(1, repeats+1):
        rep = run_dir/'repetitions'/f'rep-{i}'
        for sub in ('output','tmp','checks'):
            (rep/sub).mkdir(parents=True, exist_ok=True)
        if geom_mode == 'Full':
            shutil.copy2(ROOT/molecule/'Geom'/f'Geometry.{first+i-1}', rep/'Geometry')

    env = environment()
    setup = run_dir/f'Setup_{name}.sh'
    setup_content = slurm_header('Setup_'+name, account, cores, memory, 2,
        run_dir/'logs/setup_%j.out', run_dir/'logs/setup_%j.err')
    setup_content += env
    setup_content += f'export PLASMA_INPUTS={q(run_dir/"inputs.json")}\n'
    setup_content += f'export QCSCRATCH={q(run_dir/"setup/tmp")}\n'
    setup_content += 'mkdir -p "$QCSCRATCH"\n'
    setup_content += f'cd {q(run_dir/"setup")}\nexec "$PYTHON" {q(CODE/"setup.py")}\n'
    write(setup, setup_content)

    plasma = run_dir/f'Plasma_{name}_1.sh'
    plasma_content = slurm_header('Plasma_'+name, account, cores, memory, hours,
        run_dir/'logs/plasma_%A_%a.out', run_dir/'logs/plasma_%A_%a.err', f'1-{repeats}')
    plasma_content += env
    plasma_content += f'export PLASMA_INPUTS={q(run_dir/"inputs.json")}\n'
    plasma_content += f'REP_DIR={q(run_dir/"repetitions")}/rep-${{SLURM_ARRAY_TASK_ID}}\n'
    plasma_content += 'export QCSCRATCH="$REP_DIR/tmp"\nmkdir -p "$QCSCRATCH"\ncd "$REP_DIR"\n'
    plasma_content += f'exec "$PYTHON" {q(CODE/"main.py")}\n'
    write(plasma, plasma_content)

    validator = run_dir/'restart_validation_job.sh'
    validator_content = slurm_header('Validate_'+name, account, 1, 2, 1,
        run_dir/'logs/validate_%j.out', run_dir/'logs/validate_%j.err')
    validator_content += 'set -euo pipefail\n'
    validator_content += f'cd {q(run_dir)}\n'
    validator_content += f'exec {q(PYTHON)} {q(run_dir/"restart_validation_calder.py")}\n'
    write(validator, validator_content)

    print('Run directory:', run_dir)
    print('Conda Python:', PYTHON)
    print('Q-Chem:', QC)
    print('Submitting setup, BOMD and validator...')
    # For Full geometry, setup is still run to preserve existing workflow behaviour.
    setup_id = submit(setup)
    plasma_id = submit(plasma, 'afterok:'+setup_id)
    val_id = submit(validator, 'afterany:'+plasma_id, 'ALL,PREVIOUS_PLASMA_JOB_ID='+plasma_id)
    print('Setup job:', setup_id, 'BOMD array:', plasma_id, 'Validator:', val_id)
    print('Monitor: squeue -u $USER')
    print('Logs:', run_dir/'logs')

if __name__ == '__main__':
    main()
