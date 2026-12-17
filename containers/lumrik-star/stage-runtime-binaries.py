#!/usr/bin/env python3
"""Stage executable binary artifacts from a successful Cargo build."""
import json
import os
import shutil
import sys
from pathlib import Path


def stage(messages, destination):
    binaries = {}
    for line in messages:
        message = json.loads(line)
        if (message.get('reason') != 'compiler-artifact'
                or 'bin' not in message['target']['kind']
                or not message.get('executable')):
            continue
        path = Path(message['executable'])
        if path.name in binaries and binaries[path.name] != path:
            raise ValueError(f'Duplicate binary name: {path.name}')
        binaries[path.name] = path
    if not binaries:
        raise ValueError('Cargo reported no executable binaries')
    for path in binaries.values():
        if not path.is_file() or not os.access(path, os.X_OK):
            raise ValueError(f'Missing or non-executable artifact: {path}')
    if destination.exists():
        shutil.rmtree(destination)
    destination.mkdir(parents=True)
    for name, path in sorted(binaries.items()):
        target = destination / name
        shutil.copyfile(path, target)
        target.chmod(0o755)
        print(f'Staged {name}')
    print(f'Staged {len(binaries)} runtime binaries')


if __name__ == '__main__':
    with open(sys.argv[1]) as messages:
        stage(messages, Path(sys.argv[2]))
