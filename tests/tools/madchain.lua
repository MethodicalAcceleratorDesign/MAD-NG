--[=[
  MAD-NG build and test chain, all platforms, plain Lua 5.1 (LuaJIT of lib/luajit or any
  Lua 5.1, e.g. mad -M): no Python, no MAD needed to build the libraries.

  usage: luajit tests/tools/madchain.lua [options] step ...        (from anywhere)
  steps:
    info               platform, compilers, directories (default step)
    libs[=a,b,...]     build the libraries (luajit,lfs,lpeg,lapack,fftw3,nfft3,nlopt) from the
                       prepared sources of lib/ (see lib/README.*), copy them to bin/<os>
    check              symbols of bin/<os>/*.a needing a recent glibc (linux, lxplus)
    mad                build src/mad with src/Makefile.<os>
    utests[=m1,m2,...] run tests/utests/all.mad (or only these modules), summary of the failures
    examples[=list]    run examples/*/ex-*.mad (or those of the file list) in a scratch copy
                       (the files of the repository only, when it is a git checkout)
    all                libs check mad utests examples
  options:
    --os=<os>          macos (arm64), macosi (x86_64), linux, lxplus, windows (default: detected)
    --dry              print the commands instead of running them
    --jobs=<n>         parallel examples (default 3)
    --scratch=<dir>    scratch directory of the examples (default: <tmp>/madchain-examples)
    --longtests        run the full ex-lhc-f2002 example instead of checking its first steps
    --timeout=<s>      time limit per example (default 1800 for regular cases, none for long cases,
                       needs the command timeout)

  To run only the full LHC example before a release, put ex-lhc-f2002/ex-lhc-f2002.mad
  in a one-line file and pass --longtests examples=<file>.

  bootstrap of LuaJIT itself (once, then run this script with lib/luajit/bin/luajit):
    cd lib/luajit && make amalg PREFIX=`pwd` && make install PREFIX=`pwd`
  macosi on Apple silicon: the commands run in an x86_64 shell with the Intel Homebrew first
  in the PATH (arch -x86_64, /usr/local/bin/brew shellenv), the compilers are those of the PATH
]=]

-- arguments ------------------------------------------------------------------o

local opt, steps = { jobs=3 }, {}
for _,a in ipairs(arg) do
  local k, v = a:match('^%-%-([%w_]+)=?(.*)$')
  if k then opt[k] = v ~= '' and v or true
  else
    local s, l = a:match('^([%w_]+)=?(.*)$')
    assert(s, 'invalid argument ' .. a)
    steps[#steps+1] = { s, l ~= '' and l or nil }
  end
end
if #steps == 0 then steps[1] = { 'info' } end
opt.jobs, opt.timeout = tonumber(opt.jobs), tonumber(opt.timeout)

-- helpers --------------------------------------------------------------------o

local function q (s) return "'" .. tostring(s):gsub("'", "'\\''") .. "'" end
local function popen (cmd)
  local h = io.popen(cmd .. ' 2>/dev/null') ; if not h then return '' end
  local s = h:read'*a' ; h:close() ; return (s:gsub('%s+$', ''))
end
local function exists (f) local h = io.open(f) ; if h then h:close() end return h ~= nil end
local function readfile (f) local h = io.open(f) ; if not h then return nil end local s = h:read'*a' ; h:close() ; return s end
local function status (ok, how, code) -- os.execute of Lua 5.1 or 5.2 compat
  if type(ok) == 'number' then return ok == 0 and 0 or (ok >= 256 and ok/256 or ok) end
  return code or (ok and 0 or 1)
end
local function say (fmt, ...) io.write(string.format(fmt, ...), '\n') ; io.stdout:flush() end

-- repository root: tests/tools/madchain.lua -> ../..
local script = arg[0]
if script:sub(1,1) ~= '/' and not script:match('^%a:') then script = popen('pwd') .. '/' .. script end
local root = popen('cd ' .. q(script:match('^(.*)/[^/]*$') .. '/../..') .. ' && pwd -P')
assert(exists(root .. '/src/madl_main.mad'), 'repository root not found from ' .. arg[0])

-- platform -------------------------------------------------------------------o

local hos = jit and jit.os or (package.config:sub(1,1) == '\\' and 'Windows' or popen('uname -s'))
local harch = jit and jit.arch or popen('uname -m')
-- Apple silicon even when this Lua runs under Rosetta (x86_64 process)
local asil = (hos == 'OSX' or hos == 'Darwin') and popen('sysctl -n hw.optional.arm64') == '1'
local os_ = opt.os
if not os_ then
  if hos == 'OSX' or hos == 'Darwin' then os_ = asil and 'macos' or 'macosi' -- native arm64 by default
  elseif hos == 'Windows' then os_ = 'windows'
  elseif popen('hostname'):match('^lxplus') then os_ = 'lxplus'
  else os_ = 'linux' end
end
local plat = {
  macos   = { bin='macos' , make='Makefile.macos' , env='MACOSX_DEPLOYMENT_TARGET=15.0', lpeg='macosx', exe='mad' },
  macosi  = { bin='macosi', make='Makefile.macosi', env='MACOSX_DEPLOYMENT_TARGET=15.0', lpeg='macosx', exe='mad',
              x86=asil },
  linux   = { bin='linux' , make='Makefile.linux' , lpeg='linux', exe='mad', glibc=true },
  lxplus  = { bin='linux' , make='Makefile.lxplus', lpeg='linux', exe='mad', glibc=true },
  windows = { bin='windows', make='Makefile.windows', lpeg='linux', exe='mad.exe' },
}
local P = assert(plat[os_], 'unknown os ' .. tostring(os_))
local bin = root .. '/bin/' .. P.bin

-- run a shell command in dir (dry: print it), returns the exit status
local function sh (dir, cmd, quiet)
  local c = 'cd ' .. q(dir) .. ' && ' .. (P.env and 'export ' .. P.env .. ' && ' or '') .. cmd
  if P.x86 then c = 'arch -x86_64 /bin/zsh -c ' .. q('eval "$(/usr/local/bin/brew shellenv)" && ' .. c) end
  if opt.dry then say('[dry] %s', c) ; return 0 end
  if not quiet then say('+ %s', cmd) end
  return status(os.execute(c))
end
local function must (dir, cmd) local s = sh(dir, cmd) ; if s ~= 0 then error(cmd .. ': status ' .. s, 0) end end

-- info -----------------------------------------------------------------------o

local function info ()
  say('repository   %s', root)
  say('os           %s (host %s, this Lua %s%s)%s', os_, hos, harch, asil and ', Apple silicon' or '',
      P.x86 and ', commands in an x86_64 shell (Rosetta)' or '')
  say('libraries    %s', bin)
  say('makefile     src/%s', P.make)
  for _,c in ipairs{'gcc', 'g++', 'gfortran', 'make', 'cmake'} do
    local w = P.x86 and popen("arch -x86_64 /bin/zsh -c 'eval \"$(/usr/local/bin/brew shellenv)\"; command -v " .. c .. "'")
                    or popen('command -v ' .. c)
    say('%-12s %s', c, w ~= '' and w or 'not found')
  end
  local m = P.x86 and popen("arch -x86_64 /bin/zsh -c 'eval \"$(/usr/local/bin/brew shellenv)\"; gcc -dumpmachine'")
                  or popen('gcc -dumpmachine')
  say('gcc target   %s', m)
  local want = ({ macos='^aarch64', macosi='^x86_64' })[os_]
  if want and not m:find(want) then
    say('warning: gcc of the PATH does not target %s (%s): put the Homebrew of this architecture first in the PATH', os_, want:sub(2))
  end
end

-- libraries ------------------------------------------------------------------o

local L = root .. '/lib'
local libs = {
  { 'luajit', function ()
      local d = L .. '/luajit'
      must(d, 'make clean')
      must(d, 'make -j amalg PREFIX=`pwd` && make install PREFIX=`pwd`')
      if os_ == 'windows' then must(d .. '/src', 'make libluajit.a') end
      return { [d .. '/src/libluajit.a'] = 'libluajit.a' }
    end },
  { 'lfs', function ()
      must(L .. '/lfs', 'make clean && make lfs.a') -- no object of another architecture
      return { [L .. '/lfs/liblfs.a'] = 'liblfs.a' }
    end },
  { 'lpeg', function ()
      local mk = readfile(L .. '/lpeg/makefile') or ''
      assert(opt.dry or mk:find('\nlpeg%.a:'), 'lib/lpeg/makefile not prepared (rule lpeg.a, see lib/README.lpeg)')
      must(L .. '/lpeg', 'make clean && make ' .. P.lpeg)
      return { [L .. '/lpeg/liblpeg.a'] = 'liblpeg.a' }
    end },
  { 'lapack', function ()
      local d = L .. '/lapack'
      local mi = readfile(d .. '/make.inc') or ''
      assert(opt.dry or mi:find('CFLAGS = [^\n]*%-fPIC'), 'lib/lapack/make.inc not prepared (-fPIC, see lib/README.lapack)')
      must(d, 'make clean && make lib')
      return { [d .. '/liblapack.a'] = 'liblapack.a', [d .. '/librefblas.a'] = 'librefblas.a' }
    end },
  { 'fftw3', function ()
      must(L .. '/fftw3', './configure --disable-shared && make clean && make')
      return { [L .. '/fftw3/.libs/libfftw3.a'] = 'libfftw3.a' }
    end },
  { 'nfft3', function ()
      local d = L .. '/nfft3'
      must(d, './configure --enable-all --disable-shared --with-fftw3=`pwd`/../fftw3'
            .. ' --with-fftw3-libdir=`pwd`/../fftw3/.libs --with-fftw3-includedir=`pwd`/../fftw3/api')
      -- GCC 15+ (C23): applications/radon does not compile, the library is complete before
      sh(d, 'make clean && make -k')
      assert(opt.dry or exists(d .. '/.libs/libnfft3.a'), 'lib/nfft3/.libs/libnfft3.a not built')
      return { [d .. '/.libs/libnfft3.a'] = 'libnfft3.a' }
    end },
  { 'nlopt', function ()
      local d = L .. '/nlopt'
      local b = 'build-' .. P.bin -- one per platform, from scratch: the cmake cache keeps the compiler
      must(d, 'rm -rf ' .. b .. ' && mkdir ' .. b)
      must(d .. '/' .. b, 'cmake -DBUILD_SHARED_LIBS=OFF -DNLOPT_CXX=OFF -DNLOPT_PYTHON=OFF'
            .. ' -DNLOPT_OCTAVE=OFF -DNLOPT_MATLAB=OFF -DNLOPT_GUILE=OFF -DNLOPT_SWIG=OFF'
            .. ' -DNLOPT_TESTS=OFF -DCMAKE_POLICY_VERSION_MINIMUM=3.5 -DCMAKE_C_COMPILER=gcc .. && make')
      return { [d .. '/' .. b .. '/libnlopt.a'] = 'libnlopt.a' }
    end },
}

local function build_libs (list)
  local want = {}
  if list then for n in list:gmatch('[^,]+') do want[n] = true end end
  must(root, 'mkdir -p ' .. q(bin))
  for _,l in ipairs(libs) do
    if not list or want[l[1]] then
      say('== %s', l[1])
      for src, dst in pairs(l[2]()) do
        assert(opt.dry or exists(src), src .. ' not built')
        must(root, 'cp ' .. q(src) .. ' ' .. q(bin .. '/' .. dst))
      end
    end
  end
end

-- symbols of a recent glibc (lxplus: old glibc) ------------------------------o

local function check_libs ()
  if not P.glibc then say('check: nothing to do on %s', os_) ; return true end
  local bad = 0
  for _,f in ipairs{'libluajit.a', 'liblfs.a', 'liblpeg.a', 'liblapack.a', 'librefblas.a',
                    'libfftw3.a', 'libnfft3.a', 'libnlopt.a'} do
    local p = bin .. '/' .. f
    if opt.dry then say('[dry] nm -u %s | grep -E "__isoc23_|GLIBC_2\\.(3[4-9]|[4-9][0-9])"', p)
    elseif exists(p) then
      local s = popen('nm -u ' .. q(p) .. ' | grep -E "__isoc23_|GLIBC_2\\.(3[4-9]|[4-9][0-9])" | sort -u')
      if s ~= '' then bad = bad+1 ; say('%-14s needs a recent glibc: %s', f, (s:gsub('%s+', ' '))) end
    end
  end
  say('check: %d libraries with recent glibc symbols', bad)
  return bad == 0
end

-- mad ------------------------------------------------------------------------o

local function build_mad ()
  must(root .. '/src', 'make -f ' .. P.make .. ' clean && make -j -f ' .. P.make)
  if not opt.dry then
    must(root .. '/src', './' .. P.exe .. ' -q -e "print(MAD.env.version, MAD.env.os, MAD.env.arch)"')
  end
end

-- utests ---------------------------------------------------------------------o

local function utests (list)
  local d, log = root .. '/tests/utests', root .. '/tests/utests/madchain-utests.log'
  local s = sh(d, '../../src/' .. P.exe .. ' all.mad' .. (list and ' --only ' .. q(list) or '') .. ' > ' .. q(log) .. ' 2>&1')
  if opt.dry then return true end
  local t = readfile(log) or ''
  local fails = {}
  local sum = t:match('Ran %d+ tests[^\n]*')
  for n, name in t:gmatch('\n(%d+)%) (Test[%w_.]+)') do fails[#fails+1] = n .. ') ' .. name end
  for _,f in ipairs(fails) do say('  %s', f) end
  say('utests: %s (status %d, log %s)', sum or 'no summary', s, log)
  return s == 0 and sum ~= nil and not sum:find('[1-9]%d* failures') and not sum:find('[1-9]%d* errors')
end

-- examples -------------------------------------------------------------------o

local function long_example (f)
  return f:match('([^/]+/[^/]+)$') == 'ex-lhc-f2002/ex-lhc-f2002.mad'
end

local function examples (list)
  local D = opt.scratch or (os.getenv('TMPDIR') or '/tmp'):gsub('/$', '') .. '/madchain-examples'
  -- copy the contents (examples/. : also when examples is a link), never run in the repository
  must(root, 'mkdir -p ' .. q(D .. '/examples') .. ' ' .. q(D .. '/tests/share'))
  if not opt.dry then -- before any copy: the scratch directory must not resolve to the repository
    local real, rex = popen('cd ' .. q(D .. '/examples') .. ' && pwd -P'), popen('cd ' .. q(root .. '/examples') .. ' && pwd -P')
    assert(real ~= '' and real ~= rex and real:sub(1, #rex+1) ~= rex .. '/', 'the scratch copy is the repository examples: ' .. real)
  end
  local git = exists(root .. '/.git') and popen('command -v git') ~= '' and popen('command -v tar') ~= ''
  if git then -- only the files of the repository: examples/ may hold GB of untracked data
    must(root, 'git ls-files -z examples tests/share | tar -cf - --null -T - | (cd ' .. q(D) .. ' && tar -xf -)')
  else
    must(root, 'cp -R examples/. ' .. q(D .. '/examples') .. ' && cp -R tests/share/. ' .. q(D .. '/tests/share'))
  end
  must(root, '[ -e ' .. q(D .. '/src') .. ' ] || ln -s ' .. q(root .. '/src') .. ' ' .. q(D .. '/src'))
  local files = {}
  if list then for l in io.lines(list) do if l:find('%S') then files[#files+1] = l end end
  else
    local ls = git and "git ls-files 'ex-*/ex-*.mad'" or 'ls -1 */ex-*.mad'
    for l in popen('cd ' .. q(root .. '/examples') .. ' && ' .. ls):gmatch('[^\n]+') do files[#files+1] = l end
  end
  local function first_steps_arg (f)
    return long_example(f) and not opt.longtests and ' --check-first-steps' or ''
  end
  if opt.dry then
    for _,f in ipairs(files) do say('[dry] run %s%s', f, first_steps_arg(f)) end
    return true
  end
  local has_timeout = popen('command -v timeout') ~= ''
  local short_timeout = opt.timeout or 1800
  local long_timeout = opt.timeout or 0
  -- pool of jobs: each prints its status and its start/end times (s)
  local pool, nbad, i = {}, 0, 0
  local function start (f)
    local dir, b = f:match('^(.*)/([^/]*)$')
    local limit = long_example(f) and opt.longtests and long_timeout or short_timeout
    local tcmd = has_timeout and limit > 0 and 'timeout ' .. limit .. ' ' or ''
    local c = 'cd ' .. q(D .. '/examples/' .. dir) .. ' && t0=$(date +%s) && GNUTERM=dumb ' .. tcmd
              .. q(D .. '/src/' .. P.exe) .. ' ' .. q(b) .. first_steps_arg(f) .. ' > ' .. q(b:gsub('%.mad$', '') .. '.runlog')
              .. ' 2>&1; s=$?; echo "$s $t0 $(date +%s)"'
    pool[#pool+1] = { f, io.popen(c) }
  end
  local function finish ()
    local j = table.remove(pool, 1)
    local r = j[2]:read'*a' ; j[2]:close()
    local s, t0, t1 = r:match('(%d+) (%d+) (%d+)')
    s = tonumber(s) or -1
    if s ~= 0 then nbad = nbad+1 end
    say('%3d %7d %s', s, (tonumber(t1) or 0) - (tonumber(t0) or 0), j[1])
  end
  for _,f in ipairs(files) do
    start(f) ; if #pool >= opt.jobs then finish() end
  end
  while #pool > 0 do finish() end
  say('examples: %d run, %d with a non zero status (logs *.runlog in %s)', #files, nbad, D .. '/examples')
  return nbad == 0
end

-- main -----------------------------------------------------------------------o

local ok = true
for _,s in ipairs(steps) do
  local name, l = s[1], s[2]
  say('==== %s%s', name, l and ' ' .. l or '')
  if     name == 'info'     then info()
  elseif name == 'libs'     then build_libs(l)
  elseif name == 'check'    then ok = check_libs() and ok
  elseif name == 'mad'      then build_mad()
  elseif name == 'utests'   then ok = utests(l) and ok
  elseif name == 'examples' then ok = examples(l) and ok
  elseif name == 'all'      then
    build_libs() ; ok = check_libs() and ok ; build_mad() ; ok = utests() and ok ; ok = examples() and ok
  else error('unknown step ' .. name, 0) end
end
os.exit(ok and 0 or 1)
