#!/usr/bin/env python3
"""Branch coverage for plegma, which Mojo's toolchain does not measure: which blocks of the library a corpus runs.

usage: python3 -I experiments/validate/coverage.py instrument <src copy>
       python3 -I experiments/validate/coverage.py report <src copy> NAME=<table> [NAME=<table> ...] [--missing NAME+NAME]

`instrument` rewrites every .mojo under <src copy>/plegma, cli and capi (a copy of the tree, never the tree itself):
the first statement of every function and of every `if`, `elif`, `else`, `for`, `while`, `case`, `try`, `except` and
`finally` block becomes a call that marks the block's number in a table, and <src copy>/coverage.map lists each
number's file, line, kind and function. Build the copy with `-Xlinker <src copy>/cov.o` (coverage.sh does) and run
anything with PLEGMA_COV=<table>: the table is a file every process maps shared, so the marks of all of them add up.

`report` prints, per file, the blocks each table marked and, with --missing, every block none of the named tables
marked (file:line, its function), which is what a byte-for-byte comparison over those corpora cannot see change.

Not marked: one-line bodies (`if x: return`), conditional expressions, comprehensions, and what runs at compile time,
where no external call is allowed (functions a `comptime` value is made by, constructors that take nothing).
"""
import os
import re
import sys

BLOCK = re.compile(r"(if|elif|else|for|while|def|case|try|except|finally)\b")
# What runs at compile time, where no external call is allowed: a function a `comptime` value is made by (a lane
# constant, a table), and any constructor that can be called with nothing, since a default argument
# (`options: PoaOptions = PoaOptions()`) is built at compile time.
COMPTIME_CALL = re.compile(r"comptime\s+\w+[^=\n]*=\s*(\w+)\s*[\[(]")


def takes_nothing(signature):
    """Whether a `def __init__(out self, ...)` has a default for every argument."""
    inside = signature[signature.index("(") + 1 : signature.rindex(")")]
    arguments, depth, word = [], 0, ""
    for c in inside + ",":
        depth += (c in "([") - (c in ")]")
        if c == "," and depth == 0:
            arguments.append(word.strip())
            word = ""
        else:
            word += c
    return all("=" in a for a in arguments if a and a not in ("out self", "*", "/"))
SHIM = r"""
#include <fcntl.h>
#include <stdlib.h>
#include <sys/mman.h>
#include <unistd.h>
#define BLOCKS 65536
static unsigned char own[BLOCKS];
static unsigned char *table = own;
__attribute__((constructor)) static void plegma_cov_open(void) {
    const char *path = getenv("PLEGMA_COV");
    if (!path) return;
    int fd = open(path, O_RDWR | O_CREAT, 0644);
    if (fd < 0 || ftruncate(fd, BLOCKS) != 0) return;
    void *at = mmap(0, BLOCKS, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
    if (at != MAP_FAILED) table = at;
    close(fd);
}
void plegma_cov(int block) { table[block] = 1; }
"""


def code_of(lines):
    """Each line with its comments dropped and its string literals emptied, and whether it starts inside one."""
    code, inside, quote = [], [], None
    for line in lines:
        inside.append(quote is not None)
        out, i = [], 0
        while i < len(line):
            if quote:
                j = line.find(quote, i)
                if j < 0:
                    break
                i, quote = j + 3, None
            elif line[i] == "#":
                break
            elif line.startswith('"""', i) or line.startswith("'''", i):
                quote = line[i : i + 3]
                out.append('""')
                i += 3
            elif line[i] in "\"'":
                j = i + 1
                while j < len(line) and line[j] != line[i]:
                    j += 2 if line[j] == "\\" else 1
                out.append('""')
                i = j + 1
            else:
                out.append(line[i])
                i += 1
        code.append("".join(out))
    return code, inside


def indent(line):
    return len(line) - len(line.lstrip())


def instrument(text, first, name, at_compile_time=frozenset()):
    """`text` with a mark before the first statement of every block, and (number, line, kind, function) of each."""
    lines = text.split("\n")
    code, inside = code_of(lines)
    depth, at_depth = 0, []
    for c in code:
        at_depth.append(depth)
        depth += sum(c.count(x) for x in "([{") - sum(c.count(x) for x in ")]}")
    marks, functions = {}, []
    for i, c in enumerate(code):
        found = BLOCK.match(c.strip())
        if not found or inside[i] or at_depth[i] != 0:
            continue
        kind, ind = found.group(1), indent(lines[i])
        while functions and functions[-1][0] >= ind:
            functions.pop()
        j = i
        while j + 1 < len(code) and at_depth[j + 1] > 0:
            j += 1
        if kind == "def":
            name_of = re.match(r"\s*def (\w+)", lines[i]).group(1)
            built = name_of == "__init__" and takes_nothing(" ".join(code[i : j + 1]))
            functions.append((ind, "" if built else name_of))
        if not code[j].rstrip().endswith(":"):
            continue  # a one-line body, or no block at all
        b = j + 1
        while b < len(code) and code[b].strip() == "" and not inside[b]:
            b += 1
        if kind == "def" and b < len(code) and code[b].strip().startswith('""'):
            b += 1
            while b < len(code) and (inside[b] or code[b].strip() == ""):
                b += 1
        if b >= len(code) or indent(lines[b]) <= ind or code[b].strip() == "...":
            continue
        function = functions[-1][1] if functions else ""
        if function == "" and functions or function in at_compile_time:
            continue
        marks[b] = (first + len(marks), i + 1, kind, function, indent(lines[b]))
    out = []
    for b, line in enumerate(lines):
        if b in marks:
            out.append("%s_plegma_cov(%d)" % (" " * marks[b][4], marks[b][0]))
        out.append(line)
    out += [
        "",
        "from std.ffi import external_call as _plegma_cov_call",
        "",
        "",
        "def _plegma_cov(block: Int32):",
        '    _plegma_cov_call["plegma_cov", NoneType](block)',
        "",
    ]
    return "\n".join(out), [(m[0], name, m[1], m[2], m[3]) for m in marks.values()]


def sources(src):
    for d in ("plegma", "cli", "capi"):
        for f in sorted(os.listdir(os.path.join(src, d))):
            if f.endswith(".mojo") and not f.startswith("test_"):
                yield os.path.join(d, f)


def main():
    command, src = sys.argv[1], sys.argv[2]
    if command == "instrument":
        rows = []
        # The functions a `comptime` value is made by, and those they call in turn.
        texts = "\n".join(open(os.path.join(src, name)).read() for name in sources(src))
        bodies = {}
        for found in re.finditer(r"(?m)^( *)def (\w+)[^\n]*\n(?:\1 +[^\n]*\n|\n)*", texts):
            bodies.setdefault(found.group(2), found.group(0))
        at_compile_time, queue = set(), COMPTIME_CALL.findall(texts)
        while queue:
            function = queue.pop()
            if function in bodies and function not in at_compile_time:
                at_compile_time.add(function)
                queue += re.findall(r"(\w+)\s*[\[(]", bodies[function])
        for name in sources(src):
            path = os.path.join(src, name)
            text, marks = instrument(open(path).read(), len(rows), name, at_compile_time)
            open(path, "w").write(text)
            rows += marks
        with open(os.path.join(src, "coverage.map"), "w") as f:
            for row in rows:
                f.write("%d\t%s\t%d\t%s\t%s\n" % row)
        open(os.path.join(src, "cov.c"), "w").write(SHIM)
        print("%d blocks marked; cc -O2 -fPIC -c %s/cov.c -o %s/cov.o" % (len(rows), src, src))
    elif command == "report":
        blocks = [line.rstrip("\n").split("\t") for line in open(os.path.join(src, "coverage.map"))]
        tables, missing = {}, None
        args = sys.argv[3:]
        for k, a in enumerate(args):
            if a == "--missing":
                missing = args[k + 1].split("+")
            elif "=" in a:
                name, path = a.split("=", 1)
                tables[name] = open(path, "rb").read()
        names = list(tables)
        per_file = {}
        for number, name, line, kind, function in blocks:
            row = per_file.setdefault(name, [0] + [0] * len(names))
            row[0] += 1
            for k, t in enumerate(names):
                row[k + 1] += tables[t][int(number)]
        print("%-28s %6s  %s" % ("file", "blocks", "  ".join("%10s" % t for t in names)))
        total = [0] * (len(names) + 1)
        for name, row in per_file.items():
            total = [a + b for a, b in zip(total, row)]
            print("%-28s %6d  %s" % (name, row[0], "  ".join("%5d %3d%%" % (x, 100 * x // row[0]) for x in row[1:])))
        print("%-28s %6d  %s" % ("all", total[0], "  ".join("%5d %3d%%" % (x, 100 * x // total[0]) for x in total[1:])))
        if missing:
            print("\nmarked by none of %s:" % "+".join(missing))
            for number, name, line, kind, function in blocks:
                if not any(tables[t][int(number)] for t in missing):
                    print("%s:%s\t%s\t%s" % (name, line, kind, function))


if __name__ == "__main__":
    main()
