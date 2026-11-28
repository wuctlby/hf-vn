"""Generate cutset yaml files into run_directory/cutsets/ (sandbox-aware)."""
import argparse
import subprocess
import sys
from pathlib import Path

from utils_common import open_yaml, run_directory
from utils_log import elapsed, logger

REPO = Path(__file__).resolve().parent


def make_yaml(config_path):
    config = open_yaml(config_path)
    run = run_directory(config)
    cutset_dir = run / 'cutsets'
    cutset_dir.mkdir(parents=True, exist_ok=True)
    script = REPO.parent / 'src' / 'make_cutsets_cfgs.py'
    subprocess.run([sys.executable, str(script), config_path, '-o', str(run), '--sp_correlated'],
                   check=True, cwd=REPO.parent)
    generated = sorted(cutset_dir.glob('cutset_*.yml'))
    (cutset_dir / 'files.txt').write_text(''.join(f.name + '\n' for f in generated))
    logger.info('Generated %d cutsets in %s (%s)', len(generated), cutset_dir, elapsed())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config')
    args = parser.parse_args()
    make_yaml(args.config)
