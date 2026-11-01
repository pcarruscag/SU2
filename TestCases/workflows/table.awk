# Tables in the layout of the reference files (written by the former SU2 Python tools), included by the
# workflow scripts. The caller sets format (TECPLOT or CSV).

function zeros(n,    s) {
  s = ""
  while (n-- > 0) s = s "0"
  return s
}

# pyfloat(s): the number s formatted like Python's str(float(s)).
function pyfloat(s,    sign, p, ex, point, digits, e, n, mantissa) {
  sign = ""
  if (substr(s, 1, 1) == "-") { sign = "-"; s = substr(s, 2) } else if (substr(s, 1, 1) == "+") s = substr(s, 2)
  ex = 0
  p = match(s, /[eE]/)
  if (p) { ex = substr(s, p + 1) + 0; s = substr(s, 1, p - 1) }
  point = index(s, ".")
  if (point) { digits = substr(s, 1, point - 1) substr(s, point + 1); e = point - 1 } else { digits = s; e = length(s) }
  while (digits != "" && substr(digits, 1, 1) == "0") { digits = substr(digits, 2); e-- }
  sub(/0+$/, "", digits)
  if (digits == "") return sign "0.0"
  e += ex - 1  # value = d.ddd * 10^e
  n = length(digits)
  if (e >= 16 || e < -4) {
    mantissa = substr(digits, 1, 1) (n > 1 ? "." substr(digits, 2) : "")
    return sign mantissa "e" (e < 0 ? "-" : "+") sprintf("%02d", e < 0 ? -e : e)
  }
  if (e < 0) return sign "0." zeros(-e - 1) digits
  if (n <= e + 1) return sign digits zeros(e + 1 - n) ".0"
  return sign substr(digits, 1, e + 1) "." substr(digits, e + 2)
}

# pyrepr(x): the number x formatted like Python's str(x), i.e. the shortest representation that reads back as x.
function pyrepr(x,    p, s) {
  for (p = 1; p < 17; p++) {
    s = sprintf("%." p "g", x)
    if (s + 0 == x) break
  }
  return pyfloat(sprintf("%." p "g", x))
}

function print_line(field, n, first,    i, s) {
  s = first
  for (i = 1; i <= n; i++) s = s (i > 1 ? ", " : "") sprintf("%-" width[i] "s", field[i])
  print s
}

# header(name, n): column names name[1..n], also sets the column widths.
function header(name, n,    i, quoted) {
  for (i = 1; i <= n; i++) {
    width[i] = length(name[i]) > 16 ? length(name[i]) : 16
    quoted[i] = "\"" name[i] "\""
  }
  print_line(quoted, n, format == "TECPLOT" ? "VARIABLES=" : "")
}

# row(value, n): one line of the table.
function row(value, n) {
  print_line(value, n, format == "TECPLOT" ? "          " : "")
}
