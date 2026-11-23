#!/usr/bin/env python3
# strict check of the Fortran bind(C) declarations of src/libgtpsa/gtpsa.f90 against the
# C prototypes of src/mad_{mono,desc,tpsa,ctpsa}.h: names, number of arguments, kinds, by
# value or by reference, arrays, result types (ABI equivalence of the mapping in gtpsa.f90)
# usage: python3 tests/tools/gtpsa-f90-check.py [file.f90]
import re, sys, os
src = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'src') + '/'
f90 = open(sys.argv[1] if len(sys.argv) > 1 else src+'libgtpsa/gtpsa.f90').read()
hdr = ''
for h in ['mad_mono.h','mad_desc.h','mad_tpsa.h','mad_ctpsa.h']:
  hdr += open(src+h).read()+'\n'
hdr = re.sub(r'//[^\n]*', '', hdr)
hdr = re.sub(r'/\*.*?\*/', '', hdr, flags=re.S)

# C scalar kinds (ABI) and Fortran kinds
ckind = {'idx_t':'i32','ssz_t':'i32','int':'i32','int32_t':'i32','u32_t':'i32',
         'ord_t':'i8','log_t':'b','num_t':'f64','double':'f64','cpx_t':'c128',
         'char':'chr'}
fkind = {'c_idx_t':'i32','c_ssz_t':'i32','c_int':'i32','c_int32_t':'i32','c_ord_t':'i8',
         'c_signed_char':'i8','c_bool':'b','c_num_t':'f64','c_double':'f64','c_cpx_t':'c128',
         'c_double_complex':'c128','c_char':'chr'}
opaque = {'tpsa_t','ctpsa_t','desc_t','void','FILE'}

def cparam (p):
  p = p.strip()
  if p in ('', 'void'): return None
  p = p.replace('const', ' ')
  arr = p.count('[')
  p = re.sub(r'\[[^]]*\]', '', p)
  ptr = p.count('*') + arr
  p = p.replace('*', ' ')
  toks = p.split()
  typ = toks[0] if len(toks) > 1 else toks[0]
  if typ == 'str_t': return ('str', 0)
  if typ in ('ptr_t',): return ('ptr', 1)
  if typ in opaque: return ('ptr', ptr)            # ptr: 1 = object, 2 = array of objects
  assert typ in ckind, 'unknown C type '+typ
  return (ckind[typ], ptr)

def cret (t):
  t = t.replace('const', ' ').strip()
  ptr = t.count('*'); t = t.replace('*', ' ').strip()
  if t == 'void' and ptr == 0: return None
  if t == 'str_t': return ('ptr', 1)
  if t in opaque: return ('ptr', ptr)
  return (ckind[t], ptr)

proto = {}
for m in re.finditer(r'([\w\s\*]+?)\b(mad_\w+)\s*\(([^;{]*?)\)\s*;', hdr, re.S):
  ret = m.group(1).split('\n')[-1].strip()
  proto.setdefault(m.group(2), (ret, [x for x in m.group(3).split(',')]))

bad = []
for m in re.finditer(r'\n\s*(subroutine|function) (mad_\w+)\(([^)]*)\)(?: result\((\w+)\))? bind\(C(?:, *name="(\w+)")?\)(.*?)\n\s*end \1', f90, re.S):
  kind, name, args, res, cname, body = m.groups()
  if cname: continue                                 # bound to libc (fopen, ...)
  args = [a.strip() for a in args.split(',') if a.strip()]
  decl = {}
  for l in body.split('\n'):
    l = l.split('!')[0]
    mm = re.match(r'\s*(integer|real|complex|logical|character|type)\((\w+)\)([^:]*)::(.*)', l)
    if not mm: continue
    base, k, attrs, names = mm.groups()
    for nm in re.findall(r'(\w+)(\(\*\))?', names):
      decl[nm[0]] = (base, k, 'value' in attrs, bool(nm[1]))
  if name not in proto: bad.append((name, 'no C prototype')); continue
  cr, cps = proto[name]
  cps = [cparam(p) for p in cps]; cps = [p for p in cps if p is not None]
  if len(cps) != len(args): bad.append((name, 'arg count %d vs %d' % (len(args), len(cps)))); continue
  def ok (fd, cp):
    base, k, val, arr = fd
    ct, ptr = cp
    if ct == 'str':      # const char*: character(c_char) :: s(*) or type(c_ptr), value
      return (base == 'character' and k == 'c_char' and not val) or (base == 'type' and k == 'c_ptr' and val)
    if ct == 'ptr':
      if ptr == 1: return base == 'type' and k == 'c_ptr' and val
      return base == 'type' and k == 'c_ptr' and not val     # array of objects (by reference)
    if ptr == 0: return val and fkind.get(k) == ct and base != 'type'
    # pointer to scalar or array: same kind by reference, or c_ptr by value (optional NULL)
    return (not val and fkind.get(k) == ct and base != 'type') or (base == 'type' and k == 'c_ptr' and val)
  for a, cp in zip(args, cps):
    if a not in decl: bad.append((name, 'undeclared '+a)); continue
    if not ok(decl[a], cp): bad.append((name, '%s: fortran %s, C %s' % (a, decl[a], cp)))
  # result
  crt = cret(cr)
  if kind == 'subroutine':
    if crt is not None: bad.append((name, 'subroutine but C returns '+cr))
  else:
    if crt is None: bad.append((name, 'function but C returns void')); continue
    fd = decl.get(res)
    if not fd: bad.append((name, 'undeclared result')); continue
    base, k, val, arr = fd
    ct, ptr = crt
    good = (base == 'type' and k == 'c_ptr') if ct == 'ptr' or ptr else (fkind.get(k) == ct)
    if not good: bad.append((name, 'result: fortran %s, C %s' % (fd, cr)))
for b in bad: print(*b)
print(len(bad), 'mismatches')
