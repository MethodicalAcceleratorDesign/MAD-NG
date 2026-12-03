--[=[
 o-----------------------------------------------------------------------------o
 |
 | Lua core feature regression tests
 |
 | Methodical Accelerator Design - Copyright CERN 2016+
 | Support: http://cern.ch/mad  - mad at cern.ch
 | Authors: L. Deniau, laurent.deniau at cern.ch
 | Contrib: -
 |
 o-----------------------------------------------------------------------------o
 | You can redistribute this file and/or modify it under the terms of the GNU
 | General Public License GPLv3 (or later), as published by the Free Software
 | Foundation. This file is distributed in the hope that it will be useful, but
 | WITHOUT ANY WARRANTY OF ANY KIND. See http://gnu.org/licenses for details.
 o-----------------------------------------------------------------------------o

  Purpose:
  - Provide a small set of test suites for some Lua features.

 o-----------------------------------------------------------------------------o
]=]

-- locals ---------------------------------------------------------------------o

local utest = MAD and MAD.utest or require("luaunit")

local assertEquals       = utest.assertEquals
local assertAlmostEquals = utest.assertAlmostEquals

-- regression test suite ------------------------------------------------------o

TestLuaCore = {}

function TestLuaCore:testVexOperandWidth()
  if MAD == nil then return end
  local dis = require 'ljit_dis_x86'
  for _,v in ipairs {{0x79,'vmovd xmm0, eax'}, {0xf9,'vmovq xmm0, rax'}} do
    local text = ''
    dis.disass64(string.char(0xc4,0xe1,v[1],0x6e,0xc0),0,
                 function(s) text = text..s end)
    assertEquals(text:find(v[2],1,true) ~= nil,true)
  end
end

function TestLuaCore:testDebuggerWrappedResults()
  if MAD == nil then return end
  local dbg = MAD.dbg
  local read, write = dbg.read, dbg.write
  local hook, mask, count = debug.gethook()
  dbg.read, dbg.write = function() return 'c' end, function() end
  local env = {f=function(a,b) return a+b,nil,a*b end}
  local original = dbg.dbgfun('f',env)
  local ok,a,b,c = pcall(env.f,2,3)
  dbg.read, dbg.write = read, write
  debug.sethook(hook,mask,count)
  assertEquals(ok,true)
  assertEquals(a,5)
  assertEquals(b,nil)
  assertEquals(c,6)
  assertEquals(original(2,3),5)
end

function TestLuaCore:testDebuggerOpaqueMetatable()
  if MAD == nil then return end
  for _,token in ipairs {true,7} do
    local ok = pcall(MAD.dbg.pretty,setmetatable({}, {__metatable=token}))
    assertEquals(ok,true)
  end
end

-- modf regression test -------------------------------------------------------o

function TestLuaCore:testFrac()
  local modf = math.modf
  local eps  = 2.2204460492503131e-16
  local tiny = 2.2250738585072012e-308
  local huge = 1.7976931348623158e+308
  local inf  = 1/0
  local num = { 2^31, 2^32, 2^52, 2^53, 2^63, 2^64, huge, inf }

  local function second(a,b) return b end
  local function frac(x) return second(modf(x)) end

  for i,v in ipairs(num) do
    if v == inf then break end -- pb with luajit?
    assertEquals( frac( v+eps), second(modf( v+eps)) )
    assertEquals( frac( v-eps), second(modf( v-eps)) )
    assertEquals( frac(-v+eps), second(modf(-v+eps)) )
    assertEquals( frac(-v-eps), second(modf(-v-eps)) )
    assertEquals( frac( v+0.1), second(modf( v+0.1)) )
    assertEquals( frac( v-0.1), second(modf( v-0.1)) )
    assertEquals( frac(-v+0.1), second(modf(-v+0.1)) )
    assertEquals( frac(-v-0.1), second(modf(-v-0.1)) )
    assertEquals( frac( v+0.7), second(modf( v+0.7)) )
    assertEquals( frac( v-0.7), second(modf( v-0.7)) )
    assertEquals( frac(-v+0.7), second(modf(-v+0.7)) )
    assertEquals( frac(-v-0.7), second(modf(-v-0.7)) )
  end

  assertEquals( frac(    0) ,     0 )
  assertEquals( frac( tiny) ,  tiny )
  assertEquals( frac(  0.1) ,   0.1 )
  assertEquals( frac(  0.5) ,   0.5 )
  assertEquals( frac(  0.7) ,   0.7 )
  assertEquals( frac(    1) ,     0 )
  assertEquals( frac(  1.5) ,   0.5 )
  assertEquals( frac(  1.7) ,   0.7 )
  assertEquals( frac( huge) ,     0 )
--  assertEquals( frac(  inf) ,     0 ) -- get NaN, pb with luajit?
  assertEquals( frac(-   0) , -   0 )
  assertEquals( frac(-tiny) , -tiny )
  assertEquals( frac(- 0.1) , - 0.1 )
  assertEquals( frac(- 0.5) , - 0.5 )
  assertEquals( frac(- 0.7) , - 0.7 )
  assertEquals( frac(-   1) , -   0 )
  assertEquals( frac(- 1.5) , - 0.5 )
  assertEquals( frac(- 1.7) , - 0.7 )
  assertEquals( frac(-huge) , -   0 )
--  assertEquals( frac(- inf) ,     0 ) -- get NaN, pb with luajit?
end

-- get_primes regression test -------------------------------------------------o

local function get_primes(n)
  local function isPrimeDivisible(self, c)
    for i=3, self.prime_count do
      if self.primes[i] * self.primes[i] > c then break end
      if c % self.primes[i] == 0 then return true end
    end
    return false
  end

  local function addPrime(self, c)
    self.prime_count = self.prime_count + 1
    self.primes[self.prime_count] = c
  end

  local p = { prime_count=3, primes={ 1,2,3 } }
  local c = 5
  while p.prime_count < n do
    if not isPrimeDivisible(p, c) then
      addPrime(p, c)
    end
    c = c + 2
  end
  return p
end

function TestLuaCore:testPrimes()
  local p = get_primes(1e3)
  assertEquals( p.primes[p.prime_count-0], 7907 )
  assertEquals( p.primes[p.prime_count-1], 7901 )
  assertEquals( p.primes[p.prime_count-2], 7883 )
  assertEquals( p.primes[p.prime_count-3], 7879 )
  assertEquals( p.primes[p.prime_count-4], 7877 )
  assertEquals( p.primes[p.prime_count-5], 7873 )
end

-- find_duplicate regression test ---------------------------------------------o

local function find_duplicates(inp)
  local res = {}
  for _,v in ipairs(inp) do
    res[v] = res[v] and res[v]+1 or 1
  end
  for _,v in ipairs(inp) do
    if res[v] and res[v] > 1 then
      res[#res+1] = v
    end
    res[v] = nil
  end
  return res
end

local function find_duplicates2(inp, res)
  for i=1,#res do res[i]=nil end
  for _,v in ipairs(inp) do
    res[v] = res[v] and res[v]+1 or 1
  end
  for _,v in ipairs(inp) do
    if res[v] and res[v] > 1 then
      res[#res+1] = v
    end
    res[v] = nil
  end
end

function TestLuaCore:testDuplicates()
  local inp = {'b','a','c','c','e','a','c','d','c','d'}
  local out = {'a','c','d'}
  local res = {}
  assertEquals( find_duplicates(inp), out )
  assertEquals( find_duplicates2(inp, res) or res, out )
end

-- performance test suite -----------------------------------------------------o

Test_LuaCore = {}

function Test_LuaCore:testPrimes()
  local t0, p = os.clock()
  p = get_primes(2e5)
  local dt = os.clock() - t0
  assertEquals( p.primes[p.prime_count], 2750131 )
  assertAlmostEquals( dt , 0.5, 1 )
end

function Test_LuaCore:testDuplicates()
  local inp = {'b','a','c','c','e','a','c','d','c','d'}
  local out = {'a','c','d'}
  local t0, res = os.clock()
  for i=1,5e5 do res = find_duplicates(inp) end
  local dt = os.clock() - t0
  assertEquals( res, out )
  assertAlmostEquals( dt , 0.4, 1 )
end

function Test_LuaCore:testDuplicates2()
  local inp = {'b','a','c','c','e','a','c','d','c','d'}
  local out = {'a','c','d'}
  local res = {}
  local t0 = os.clock()
  for i=1,5e5 do find_duplicates2(inp, res) end
  local dt = os.clock() - t0
  assertEquals( res, out )
  assertAlmostEquals( dt , 0.2, 1 )
end

function Test_LuaCore:testLinkedList()
  local nxt = {}

  local function generate(n)
    local t = {x=1}
    for j=1,n do t = {[nxt]=t} end
    return t
  end

  local function find(t,k)
    if t[k] ~= nil then return t[k] end
    return find(t[nxt],k)
  end

  local l, s, n = generate(10), 0, 5e6
  local t0 = os.clock()
  for i=1,n do s = s + find(l, 'x') end
  local dt = os.clock() - t0
  assertEquals( s, n )
  assertAlmostEquals( dt , 0.5, 1 )
end

function TestLuaCore:testLoopLeftNotBlacklisted()
  -- a loop left after one iteration (one particle) must stay compilable when its trip count
  -- grows (100 particles): LuaJIT blacklisted it for ever after about 11 aborted recordings
  -- "leaving loop in root trace" and the loop stayed interpreted (lib/luajit lj_trace.c)
  local util, bcnames = require 'jit.util', require 'ljit_vmdef'.bcnames
  local sqrt, sin, cos = math.sqrt, math.sin, math.cos
  local function nojit () end ; jit.off(nojit) -- no trace through map: only its loop can compile
  local function map (m, k)                    -- long body: not unrolled in the caller
    nojit()
    for i=1,m.n do
      local p = m[i]
      local x, px, y, py, t, pt = p.x, p.px, p.y, p.py, p.t, p.pt
      local ip = 1/sqrt(1 + 2*pt + pt*pt)
      local c, s = cos(k*ip), sin(k*ip)
      local nx, npx = x*c + px*s*ip, px*c - x*s*k
      local ny, npy = y*c + py*s*ip, py*c - y*s*k
      p.t = t - (x*nx + y*ny)*ip*0.5 - (px*npx + py*npy)*ip*0.25
      p.x, p.px, p.y, p.py = nx, npx, ny, npy
    end
  end
  local function loop () -- name of the loop instruction of map
    for pc=1,util.funcinfo(map).bytecodes-1 do
      local o = util.funcbc(map, pc) % 256
      local n = bcnames:sub(o*6+1, o*6+6):gsub(' ', '')
      if n:find('FORL') then return n end
    end
  end
  local m1, m100 = { n=1 }, { n=100 }
  for i=1,100 do m100[i] = { x=1e-3, px=0, y=1e-3, py=0, t=0, pt=1e-3 } end
  m1[1] = m100[1]
  assertEquals( loop(), 'FORL' )
  for r=1,100000 do map(m1, 0.1) ; map(m1, -0.1) end
  assertEquals( loop(), 'FORL' )  -- was IFORL: blacklisted
  if jit.status() then
    for r=1,2000 do map(m100, 0.1) ; map(m100, -0.1) end
    assertEquals( loop(), 'JFORL' ) -- compiled
  end
end

-- end ------------------------------------------------------------------------o

-- run as a standalone test
if MAD == nil then
  os.exit( utest.LuaUnit.run() )
end
