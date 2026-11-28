"""Resolve explicit files, directories and text manifests without silent omissions."""
from pathlib import Path
import os
import warnings

def list_files(input_path, prefix='AnalysisResults', suffix='.root', exfix='', subdir='', exdir='', strict=False):
    """Return sorted, unique absolute paths, accepting mixed input lists.
    - `exdir`: exclude directories containing this string
    - `exfix`: exclude files containing this string
    - `strict`: raise FileNotFoundError for missing files instead of warning
    """
    found, active = set(), set()

    def missing(path):
        if strict:
            raise FileNotFoundError(path)
        warnings.warn(f'Skipping missing or non-file input: {path}', stacklevel=2)

    def add_file(path):
        if (path.name.startswith(prefix) and path.name.endswith(suffix)
                and (not subdir or subdir in str(path.parent))
                and (not exfix or exfix not in path.name)
                and (not exdir or exdir not in str(path.parent))):
            if path.is_file():
                found.add(str(path.resolve()))
            else:
                missing(path)

    def visit(value, base_dir=None):
        path = Path(value).expanduser()
        if not path.is_absolute():
            path = (base_dir or Path.cwd()) / path
        if not path.exists():
            missing(path)
            return
        if path.is_dir(): 
        # directory
            for directory, children, files in os.walk(path):
                children[:] = sorted(child for child in children if not exdir or exdir not in str(Path(directory) / child))
                for filename in sorted(files):
                    add_file(Path(directory) / filename)
        elif path.suffix.lower() == '.txt' and path.is_file(): 
        # input txt
            path = path.resolve()  # manifest-relative entries and cycle detection
            if path in active:
                raise ValueError(f'Recursive input manifest: {path}')
            active.add(path)
            for line in path.read_text().splitlines():
                if line.strip() and not line.lstrip().startswith('#'):
                    visit(line.strip(), path.parent)
            active.remove(path)
        else:
        # file
            add_file(path)

    values = [input_path] if isinstance(input_path, (str, os.PathLike)) else input_path
    if not isinstance(values, (list, tuple)):
        raise TypeError('Input must be a path or a list of paths')
    for value in values:
        visit(value)
    if not found:
        raise ValueError(f'No input files match: {input_path}')
    return sorted(found)
