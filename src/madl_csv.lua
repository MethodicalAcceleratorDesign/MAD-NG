--
-- csv.lua: strict CSV (RFC 4180) reader and writer for MAD, based on ftcsv
--
-- Copyright (c) 2016-2025 Fourier Transformer (ftcsv 1.5.0)
--
-- Permission is hereby granted, free of charge, to any person obtaining a copy of
-- this software and associated documentation files (the "Software"), to deal in
-- the Software without restriction, including without limitation the rights to
-- use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies
-- of the Software, and to permit persons to whom the Software is furnished to do
-- so, subject to the following conditions:
--
-- The above copyright notice and this permission notice shall be included in all
-- copies or substantial portions of the Software.
--
-- THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
-- IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
-- FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
-- AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
-- LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
-- OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
-- SOFTWARE.
--
-- MAD: kept from ftcsv the byte scanning (fast with LuaJIT), the UTF-8 BOM, the record ends
-- CR, LF and CRLF, the checks of the headers and of the number of fields per record, the
-- quoting of the encoder and the test files (csv-spectrum). Rewritten strict: text after a
-- closing quote, a quote inside an unquoted field, an unterminated quote, a record with another
-- number of fields and duplicated or empty header names are errors; no rename, fieldsToKeep,
-- headerFunc, ignoreQuotes, parseLine or code generated with load. Added as the json module:
-- read, write, print, numbers written without loss (%.17g or short), option number to read them.

local csv = { _version = "ftcsv 1.5.0 (MAD strict)" }

local byte, sub, find, fmt, concat = string.byte, string.sub, string.find, string.format, table.concat
local huge = math.huge

local QUOTE, CR, LF = 34, 13, 10

-- errors -------------------------------------------------------------------o

local function csv_error (str, pos, msg, ...)
  local line, i = 1, 1
  while true do -- line of pos (CR, LF and CRLF end a line)
    local j = find(str, "[\r\n]", i)
    if not j or j >= pos then break end
    if byte(str, j) == CR and byte(str, j+1) == LF then j = j+1 end
    line, i = line+1, j+1
  end
  error(fmt("csv: %s (line %d)", fmt(msg, ...), line), 0)
end

-- numbers ------------------------------------------------------------------o

local function is_digit (c) return c and c >= 48 and c <= 57 end

-- unquoted field to number if it follows [+-](d+[.d*]|.d+)[(e|E)[+-]d+] or [+-]nan|inf|infinity
-- (case insensitive), the formats of Python, pandas and spreadsheets; nil otherwise
-- (tonumber alone also takes spaces, hexadecimal numbers, ...)
local function tonum (f)
  local n, i, c = #f, 1, byte(f, 1)
  if c == 43 or c == 45 then i = 2 end            -- + -
  local i0, nd = i, 0
  while is_digit(byte(f, i)) do i = i+1 end
  nd = i-i0
  if byte(f, i) == 46 then                        -- .
    i = i+1
    local i1 = i
    while is_digit(byte(f, i)) do i = i+1 end
    nd = nd + i-i1
  end
  if nd == 0 then
    local w = sub(f, i0):lower()
    if w == "nan" then return 0/0 end
    if w == "inf" or w == "infinity" then return c == 45 and -huge or huge end
    return nil
  end
  c = byte(f, i)
  if c == 101 or c == 69 then                     -- e E
    i = i+1
    c = byte(f, i)
    if c == 43 or c == 45 then i = i+1 end
    local i2 = i
    while is_digit(byte(f, i)) do i = i+1 end
    if i == i2 then return nil end
  end
  if i <= n then return nil end
  return tonumber(f)
end

-- decode -------------------------------------------------------------------o

-- header names: unique non empty strings
local function check_header (hdr, str, pos)
  for j=1,#hdr do
    local h = hdr[j]
    if type(h) ~= "string" or h == "" then
      csv_error(str, pos, "invalid header name #%d (non empty string expected)", j)
    end
    for k=1,j-1 do
      if hdr[k] == h then csv_error(str, pos, "duplicated header name '%s'", h) end
    end
  end
end

-- records of str as arrays of fields; number: unquoted fields to numbers, empty: value of the
-- empty unquoted fields, raw1: first record (header) kept as read
local function parse (str, sep, number, empty, raw1)
  local n, i = #str, 1
  if byte(str, 1) == 239 and byte(str, 2) == 187 and byte(str, 3) == 191 then i = 4 end -- BOM
  local recs, nrec, ncol = {}, 0, nil
  local rec, nf, rpos, blank = {}, 0, i, false

  local function endrec ()
    if blank then                                 -- empty line: no record (as Python)
    elseif not ncol then
      ncol = nf
      if raw1 then check_header(rec, str, rpos) end
    elseif nf ~= ncol then
      csv_error(str, rpos, "record %d has %d fields, %d expected", nrec+1, nf, ncol)
    end
    if not blank then nrec = nrec+1 ; recs[nrec] = rec end
    rec, nf = {}, 0
  end

  while i <= n do
    local c, val = byte(str, i), nil

    if c == QUOTE then                            -- quoted field
      local j, parts, np = i+1, nil, 0
      while true do
        local k = find(str, '"', j, true)
        if not k then csv_error(str, i, "unterminated quoted field") end
        if byte(str, k+1) == QUOTE then           -- "" is an escaped quote
          np = np+1 ; parts = parts or {} ; parts[np] = sub(str, j, k) ; j = k+2
        else
          if parts then np = np+1 ; parts[np] = sub(str, j, k-1) ; val = concat(parts)
          else val = sub(str, j, k-1) end
          i = k+1 ; break
        end
      end
      c = byte(str, i)
      if c and c ~= sep and c ~= CR and c ~= LF then
        csv_error(str, i, "unexpected character after a closing quote")
      end
      blank = false
    else                                          -- unquoted field
      local j = i
      while c and c ~= sep and c ~= CR and c ~= LF do
        if c == QUOTE then csv_error(str, j, "quote inside an unquoted field") end
        j = j+1 ; c = byte(str, j)
      end
      blank = j == rpos and c ~= sep              -- nothing on the line
      if j == i then val = (raw1 and nrec == 0) and "" or empty
      else
        val = sub(str, i, j-1)
        if number and not (raw1 and nrec == 0) then val = tonum(val) or val end
      end
      i = j
    end

    nf = nf+1 ; rec[nf] = val

    if c == sep then                              -- next field (empty if at the end)
      i = i+1
      if i > n then nf = nf+1 ; rec[nf] = (raw1 and nrec == 0) and "" or empty ; endrec() end
    else                                          -- end of record: CR, LF, CRLF or end
      if c == CR and byte(str, i+1) == LF then i = i+2 else i = i+1 end
      endrec() ; rpos = i
    end
  end
  return recs, nrec
end

local function get_sep (opt)
  local sep = opt.sep or ","
  if type(sep) ~= "string" or #sep ~= 1 or sep == '"' or sep == "\r" or sep == "\n" then
    error("csv: invalid separator (one character, not a quote or a line break)", 3)
  end
  return sep
end

function csv.decode (str, opt_)
  if type(str) ~= "string" then
    error("csv: expected argument of type string, got " .. type(str), 2)
  end
  local opt = opt_ or {}
  local sep, empty = byte(get_sep(opt)), opt.empty
  if empty == nil then empty = "" end
  local recs, nrec = parse(str, sep, opt.number, empty, opt.header ~= false)
  if opt.header == false then return recs end

  local hdr = recs[1] or {}
  local rows = {}
  for i=2,nrec do
    local rec, row = recs[i], {}
    for j=1,#hdr do row[hdr[j]] = rec[j] end
    rows[i-1] = row
  end
  return rows, hdr
end

-- encode -------------------------------------------------------------------o

local function need_quote (s, sep)
  for i=1,#s do
    local c = byte(s, i)
    if c == sep or c == QUOTE or c == CR or c == LF then return true end
  end
  return false
end

local function quote (s) return '"' .. s:gsub('"', '""') .. '"' end

local function encode_number (v, short)
  if v ~= v then return "nan" end
  if v >= huge then return "inf" end
  if v <= -huge then return "-inf" end
  -- no digit lost (exchange format): %.17g, short: the shortest of 15, 16 or 17 digits
  if not short then return fmt("%.17g", v) end
  local s = fmt("%.15g", v)
  if tonumber(s) ~= v then
    s = fmt("%.16g", v)
    if tonumber(s) ~= v then s = fmt("%.17g", v) end
  end
  return s
end

-- quote: "minimal" (default), "strings" (all but numbers), "all"
local function encode_field (v, sep, qall, qstr, short)
  local t = type(v)
  if t == "number" then
    local s = encode_number(v, short)
    return qall and '"' .. s .. '"' or s
  elseif t == "string" then
    return (qall or qstr or need_quote(v, sep)) and quote(v) or v
  elseif t == "boolean" then
    return (qall or qstr) and (v and '"true"' or '"false"') or tostring(v)
  elseif t == "nil" then
    return (qall or qstr) and '""' or ""
  end
  error("csv: unexpected value of type '" .. t .. "'", 0)
end

local function encode (rows, opt)
  local sep  = get_sep(opt)
  local sepb = byte(sep)
  local eol  = opt.eol or "\n"
  local q    = opt.quote or "minimal"
  if q ~= "minimal" and q ~= "strings" and q ~= "all" then
    error("csv: invalid quote option '" .. tostring(q) .. "'", 0)
  end
  local qall, qstr, short = q == "all", q == "strings", opt.short
  assert(type(rows) == "table", "csv: invalid rows (table expected)")

  local hdr, keyed = opt.header, rows[1] ~= nil and rows[1][1] == nil and next(rows[1]) ~= nil
  if keyed and not hdr then -- names of the first row, sorted
    hdr = {}
    for k in pairs(rows[1]) do
      if type(k) ~= "string" then error("csv: invalid key in row 1 (string expected)", 0) end
      hdr[#hdr+1] = k
    end
    table.sort(hdr)
  end
  local ncol = hdr and #hdr or rows[1] and #rows[1] or 0

  local out, no, rec = {}, 0, {}
  local function line (n)                         -- a record of one empty field is ""
    no = no+1
    out[no] = n == 1 and rec[1] == "" and '""' or concat(rec, sep, 1, n)
  end
  if hdr then
    for j=1,#hdr do
      if type(hdr[j]) ~= "string" or hdr[j] == "" then
        error(fmt("csv: invalid header name #%d (non empty string expected)", j), 0)
      end
      rec[j] = encode_field(hdr[j], sepb, qall, false, short)
    end
    line(#hdr)
  end
  local idx = keyed and {} or nil
  if idx then for j=1,ncol do idx[hdr[j]] = true end end
  for i=1,#rows do
    local row = rows[i]
    if type(row) ~= "table" then error(fmt("csv: invalid row %d (table expected)", i), 0) end
    if keyed then
      for k in pairs(row) do -- as Python DictWriter: no key outside the header
        if not idx[k] then error(fmt("csv: row %d has key '%s' not in the header", i, tostring(k)), 0) end
      end
      for j=1,ncol do rec[j] = encode_field(row[hdr[j]], sepb, qall, qstr, short) end
    else
      if #row > ncol then error(fmt("csv: row %d has %d fields, %d expected", i, #row, ncol), 0) end
      for j=1,ncol do rec[j] = encode_field(row[j], sepb, qall, qstr, short) end
    end
    line(ncol)
  end
  return no > 0 and concat(out, eol) .. eol or ""
end

function csv.encode (rows, opt_)
  local ok, res = pcall(encode, rows, opt_ or {})
  if not ok then error(res, 0) end
  return res
end

-- files (as the json module) -----------------------------------------------o

function csv.write (filnam_, rows, opt_)
  local str = csv.encode(rows, opt_)
  local file = assert(MAD.utility.openfile(filnam_, 'w'),
                      "unable to open CSV file in write mode")
  file:write(str)
  if type(filnam_) == 'string' then file:close() else file:flush() end
end

function csv.print (rows, opt_)
  csv.write(io.stdout, rows, opt_)
end

function csv.read (filnam_, opt_)
  local file = assert(MAD.utility.openfile(filnam_, 'r'),
                      "unable to open CSV file in read mode")
  local str = file:read("*a")
  if type(filnam_) == 'string' then file:close() end
  return csv.decode(str, opt_)
end

return { csv = csv } -- MAD
