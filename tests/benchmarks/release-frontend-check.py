"""Check MAD command-line error propagation with a separately built executable."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

exe = str(Path(sys.argv[1]).resolve())
base_env = {k: v for k, v in os.environ.items()
            if k not in ('LUA_INIT', 'MAD_INIT')}
results = []


def check(name, args, source=None, status=0, env=None, absent=None):
    run = subprocess.run([exe, '-q', *args], input=source, text=True,
                         capture_output=True, env=env or base_env)
    results.append({'case': name, 'status': run.returncode})
    assert run.returncode == status, (name, run.returncode, run.stderr)
    if absent:
        assert absent not in run.stdout, (name, run.stdout)


check('stdin success', [], 'assert(1+2 == 3)\n')
check('stdin runtime error', [], "error('audit failure')\n", 1)
check('stdin syntax error', [], 'local = 1\n', 1)
check('explicit stdin error', ['-'], "error('audit failure')\n", 1)
check('plain Lua stdin error', ['-M'], "error('audit failure')\n", 1)
check('chunk error', ['-e', "error('audit failure')"], status=1)
with tempfile.TemporaryDirectory() as tmp:
    script = Path(tmp) / 'error.mad'
    script.write_text("error('audit failure')\n")
    check('script error', [str(script)], status=1)
env = dict(base_env, LUA_INIT="package.preload.madl_main=function() "
           "error('audit initialization failure') end")
check('initialization error', ['-e', "print('unexpected continuation')"],
      status=1, env=env, absent='unexpected continuation')
check('ignore initialization environment', ['-E', '-e', 'assert(MAD)'], env=env)
env = dict(base_env, HOME='x'*8192)
check('oversized home path', ['-e', 'assert(MAD)'], status=1, env=env)
with tempfile.TemporaryDirectory() as tmp:
    env = dict(base_env, PATH=':'.join(['x'*100]*60 + [str(Path(exe).parent)]))
    run = subprocess.run(['mad', '-q', '-e',
                          "assert(MAD.env.progpath ~= '')"],
                         executable=exe, cwd=tmp, env=env,
                         text=True, capture_output=True)
    results.append({'case': 'long search path', 'status': run.returncode})
    assert run.returncode == 0, run.stderr
print(json.dumps(results, indent=2))
