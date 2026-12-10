#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
Check terminal output and error messages in OpenSn C++ sources.

Terminal output goes through the logger. These checks report three kinds of findings:

  direct-output     A write to std::cout, std::cerr, or std::clog, or a call to printf, fprintf,
                    puts, fputs, or py::print. Flushing a stream is allowed.
  manual-timestamp  A use of program_timer.GetTimeString(). The logger already starts every line
                    with the elapsed time.
  punctuation       A log message line that breaks the rule in AGENTS.md: a single-sentence line
                    does not end with a period, and a line with more than one sentence ends with
                    one.

The punctuation check reads only the text written directly into a log statement
(log.Log*() << ... or Logger::GetInstance().Log*() << ...). std::endl ends a line of the message.
A line that ends with a value, or text built elsewhere and then logged, is not checked. A period
after an abbreviation such as "e.g." reads as a sentence end. A punctuation finding is reported on
the line of the text that ends the message line.

The logger itself, framework/logging/, is not checked for terminal output. To allow one of these
findings, put the comment "terminal-output-ok: <reason>" on the reported line or on the line before
it.

Errors are raised with the macros in framework/utils/error.h, with messages that follow "Errors" in
doc/source/devguide/coding_standard.rst. These checks report four kinds of findings:

  raw-throw         A throw of std::invalid_argument, std::logic_error, std::runtime_error, or
                    std::out_of_range instead of the error macros.
  function-name     A use of __PRETTY_FUNCTION__, __FUNCTION__, or __func__.
  cxx-name          A C++ name with "::", such as Class::Method, in the text of an error message.
  error-period      An error message whose text ends without a period. A message that ends with a
                    value is not checked.

To allow one of these findings, put the comment "error-message-ok: <reason>" on the reported line or
on the line before it. Each opt-out comment allows one finding. The text counts only in a comment.

Usage:
  tools/developer/check-terminal-output.py            Check framework/, modules/, python/,
                                                       and pyopensn/.
  tools/developer/check-terminal-output.py FILE...    Check the given files.

The exit status is 1 when there are findings and 0 otherwise.
"""

import os
import re
import subprocess
import sys

SOURCE_DIRS = ["framework", "modules", "python", "pyopensn"]
SOURCE_EXTENSIONS = (".c", ".cc", ".cpp", ".cxx", ".h", ".hh", ".hpp", ".cu", ".cuh")
OUTPUT_EXEMPT_PREFIXES = ("framework/logging/",)
ERROR_EXEMPT_FILES = ("framework/utils/error.h",)
OUTPUT_OPT_OUT = "terminal-output-ok:"
ERROR_OPT_OUT = "error-message-ok:"

DIRECT_OUTPUT = re.compile(
    r"\bstd::(cout|cerr|clog)\b(?!\s*\.\s*flush\s*\(\s*\)|\s*<<\s*std::flush\s*;)"
    r"|(?<![\w.>])(?:std::)?(printf|fprintf|puts|fputs)\s*\("
    r"|\bpy::print\s*\(")
MANUAL_TIMESTAMP = re.compile(r"\bprogram_timer\s*\.\s*GetTimeString\s*\(")
LOG_CALL = re.compile(r"(?:\blog|Logger::GetInstance\(\s*\))\s*\.\s*Log\w*\s*\(")
# Stream items that write no text.
SILENT_ITEMS = re.compile(
    r"^(?:(?:std|opensn)::)?(flush|no_wrap|no_prefix|fixed|scientific|defaultfloat|left|"
    r"right|setprecision\(.*\)|setw\(.*\)|setfill\(.*\))$", re.S)
# A stream item that ends the line.
ENDL = re.compile(r"^(?:std::)?endl$")
# A sentence end followed by more of the line. Closing quotes and brackets may follow the mark.
SENTENCE_BREAK = re.compile(r"[.!?][\"')\]]*\s+\S")
VALUE = "\0"

ERROR_MACRO = re.compile(
    r"\bOpenSn(InvalidArgument|LogicalError|RuntimeError|OutOfRange|InternalError)(If)?\s*\(")
RAW_THROW = re.compile(
    r"\bthrow\s+std::(invalid_argument|logic_error|runtime_error|out_of_range)\b")
FUNCTION_NAME = re.compile(r"\b__(PRETTY_FUNCTION|FUNCTION|func)__\b")
CXX_NAME = re.compile(r"\b[A-Za-z_]\w*::~?[A-Za-z_]\w*")


def Lex(source):
    """
    Returns the source with comments blanked, the source with comments and string and character
    literals blanked, the string literals as (start, end, text) spans, and, for each opt-out marker,
    the number of opt-out comments on each line. Blanking keeps every newline, so positions and line
    numbers match the source.
    """
    no_comments = list(source)
    code = list(source)
    literals = []
    opt_outs = {OUTPUT_OPT_OUT: {}, ERROR_OPT_OUT: {}}
    i = 0
    n = len(source)

    def CountOptOuts(start, end):
        for marker, counts in opt_outs.items():
            k = source.find(marker, start, end)
            while k >= 0:
                line = LineOf(source, k)
                counts[line] = counts.get(line, 0) + 1
                k = source.find(marker, k + len(marker), end)

    def Blank(chars, start, end):
        for k in range(start, end):
            if chars[k] != "\n":
                chars[k] = " "

    while i < n:
        c = source[i]
        if source.startswith("//", i):
            end = source.find("\n", i)
            end = n if end < 0 else end
            CountOptOuts(i, end)
            Blank(no_comments, i, end)
            Blank(code, i, end)
            i = end
        elif source.startswith("/*", i):
            end = source.find("*/", i + 2)
            end = n if end < 0 else end + 2
            CountOptOuts(i, end)
            Blank(no_comments, i, end)
            Blank(code, i, end)
            i = end
        elif c == '"':
            start = i
            raw = re.search(r'(?:u8|[uUL])?R$', source[max(0, i - 3):i])
            if raw:
                start = i - len(raw.group(0))
                close_paren = source.find("(", i)
                delimiter = source[i + 1:close_paren]
                end = source.find(")" + delimiter + '"', close_paren)
                end = n if end < 0 else end + len(delimiter) + 2
                text = source[close_paren + 1:end - len(delimiter) - 2]
            else:
                j = i + 1
                while j < n and source[j] != '"':
                    j += 2 if source[j] == "\\" else 1
                end = min(j + 1, n)
                text = Unescape(source[i + 1:end - 1])
            literals.append((start, end, text))
            Blank(code, start, end)
            i = end
        elif c == "'":
            # A character literal, which may have an encoding prefix (L'x', u'x', U'x', u8'x'). A
            # digit separator such as 1'000 follows a character of a number.
            prefix = re.search(r"(?:u8|[uUL])$", source[max(0, i - 2):i])
            start = i - len(prefix.group(0)) if prefix else i
            if start > 0 and (source[start - 1].isalnum() or source[start - 1] == "_"):
                i += 1
                continue
            j = i + 1
            while j < n and source[j] != "'":
                j += 2 if source[j] == "\\" else 1
            end = min(j + 1, n)
            Blank(code, start, end)
            i = end
        else:
            i += 1
    return "".join(no_comments), "".join(code), literals, opt_outs


def Unescape(text):
    """Turns the newline and quote escapes of a C++ string literal into their characters."""
    return text.replace("\\n", "\n").replace('\\"', '"').replace("\\t", "\t")


def StatementEnd(code, start):
    """Returns the position of the semicolon that ends the statement starting at start."""
    depth = 0
    for k in range(start, len(code)):
        c = code[k]
        if c in "([{":
            depth += 1
        elif c in ")]}":
            depth -= 1
            if depth < 0:
                return k
        elif c == ";" and depth == 0:
            return k
    return len(code)


def StreamItems(code, start, end):
    """Returns the (start, end) spans of the items after each top-level << in code[start:end]."""
    items = []
    depth = 0
    item_start = None
    k = start
    while k < end:
        c = code[k]
        if c in "([{":
            depth += 1
        elif c in ")]}":
            depth -= 1
        elif code.startswith("<<", k) and depth == 0:
            if item_start is not None:
                items.append((item_start, k))
            item_start = k + 2
            k += 1
        k += 1
    if item_start is not None:
        items.append((item_start, end))
    return items


def MessageText(code, no_comments, literals, items):
    """
    Returns the message text, with VALUE in place of each item that is not a string literal and a
    newline for std::endl, and the source position of each of its characters.
    """
    text = ""
    positions = []

    def Append(piece, position):
        nonlocal text
        text += piece
        positions.extend([position] * len(piece))

    for item_start, item_end in items:
        item_code = code[item_start:item_end].strip()
        item_literals = [lit for lit in literals if item_start <= lit[0] and lit[1] <= item_end]
        item_text = " ".join(no_comments[item_start:item_end].split())
        if item_literals and item_code == "":
            for start, _, literal_text in item_literals:
                Append(literal_text, start)
        elif ENDL.match(item_text):
            Append("\n", item_start)
        elif SILENT_ITEMS.match(item_text):
            continue
        else:
            Append(VALUE, item_start)
    return text, positions


def PunctuationProblem(line):
    """Returns why a message line breaks the punctuation rule, or None."""
    line = line.rstrip()
    if line == "" or line.endswith(VALUE):
        return None
    ending = line.rstrip("\"')]")
    multi_sentence = SENTENCE_BREAK.search(line) is not None
    if not multi_sentence and ending.endswith(".") and not ending.endswith(".."):
        return "a single-sentence log message does not end with a period"
    if multi_sentence and ending[-1:] not in (".", "!", "?", ":"):
        return "a log message with more than one sentence ends with a period"
    return None


def LineOf(source, position):
    return source.count("\n", 0, position) + 1


def ErrorMessageSpan(code, open_paren, has_condition):
    """Returns the (start, end) span of the message argument of an error macro call."""
    close = StatementEnd(code, open_paren + 1)
    start = open_paren + 1
    if has_condition:
        depth = 0
        for k in range(start, close):
            c = code[k]
            if c in "([{":
                depth += 1
            elif c in ")]}":
                depth -= 1
            elif c == "," and depth == 0:
                return k + 1, close
        return close, close
    return start, close


def EndsWithPeriod(text):
    """Returns whether a message text, without trailing space or closing marks, ends a sentence."""
    ending = text.rstrip().rstrip("\"'`)]")
    return ending.endswith((".", "!", "?"))


def CheckFile(path, check_output, check_errors):
    with open(path, encoding="utf-8", errors="replace") as file:
        source = file.read()
    no_comments, code, literals, opt_outs = Lex(source)
    findings = []

    def Report(position, kind, message, marker):
        # An opt-out comment on the reported line or the line before it allows one finding.
        line = LineOf(source, position)
        counts = opt_outs[marker]
        for opt_out_line in (line, line - 1):
            if counts.get(opt_out_line, 0) > 0:
                counts[opt_out_line] -= 1
                return
        findings.append((path, line, kind, message))

    if check_output:
        for match in DIRECT_OUTPUT.finditer(code):
            Report(match.start(), "direct-output",
                   f"'{match.group(0).strip()}' writes to the terminal without the logger",
                   OUTPUT_OPT_OUT)
        for match in MANUAL_TIMESTAMP.finditer(code):
            Report(match.start(), "manual-timestamp", "the logger already prints the elapsed time",
                   OUTPUT_OPT_OUT)

        for match in LOG_CALL.finditer(code):
            call_end = StatementEnd(code, match.end())
            end = StatementEnd(code, call_end + 1)
            items = StreamItems(code, call_end + 1, end)
            if not items:
                continue
            text, positions = MessageText(code, no_comments, literals, items)
            line_start = 0
            for message_line in text.split("\n"):
                problem = PunctuationProblem(message_line)
                if problem:
                    last = line_start + len(message_line.rstrip()) - 1
                    Report(positions[last], "punctuation",
                           f"{problem}: \"{message_line.strip().replace(VALUE, '<value>')}\"",
                           OUTPUT_OPT_OUT)
                line_start += len(message_line) + 1

    if check_errors:
        for match in RAW_THROW.finditer(code):
            Report(match.start(), "raw-throw",
                   f"'{match.group(0)}' instead of the error macros in framework/utils/error.h",
                   ERROR_OPT_OUT)
        for match in FUNCTION_NAME.finditer(code):
            Report(match.start(), "function-name",
                   f"'{match.group(0)}' puts a C++ function name in a message", ERROR_OPT_OUT)
        for match in ERROR_MACRO.finditer(code):
            start, end = ErrorMessageSpan(code, match.end() - 1, match.group(2) is not None)
            message_literals = [lit for lit in literals if start <= lit[0] and lit[1] <= end]
            for literal_start, _, text in message_literals:
                name = CXX_NAME.search(text)
                if name:
                    Report(literal_start, "cxx-name",
                           f"'{name.group(0)}' names C++ code in an error message", ERROR_OPT_OUT)
            # The message ends with text when its last string literal is outside any call and
            # nothing follows it. Text that a call returns, such as Describe("x"), is not checked.
            if message_literals:
                last_start, last_end, last_text = message_literals[-1]
                depth = code[start:last_start].count("(") - code[start:last_start].count(")")
                ends_with_text = depth == 0 and code[last_end:end].strip() == ""
                if ends_with_text and not EndsWithPeriod(last_text):
                    Report(last_start, "error-period",
                           f"an error message does not end with a period: \"{last_text.strip()}\"",
                           ERROR_OPT_OUT)
    return findings


def RepositoryRoot():
    """The repository root, from the location of this script in tools/developer/."""
    return os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def DefaultFiles(root):
    output = subprocess.run(
        ["git", "ls-files", "--cached", "--others", "--exclude-standard", "--"] + SOURCE_DIRS,
        cwd=root, check=True, capture_output=True, text=True).stdout
    paths = [os.path.join(root, path) for path in output.split("\n")]
    return [path for path in paths if path.endswith(SOURCE_EXTENSIONS) and os.path.isfile(path)]


def main(argv):
    if any(arg in ("-h", "--help") for arg in argv):
        print(__doc__.strip())
        return 0
    root = RepositoryRoot()
    paths = argv if argv else DefaultFiles(root)
    findings = []
    for path in paths:
        relative = os.path.relpath(os.path.abspath(path), root).replace(os.sep, "/")
        findings.extend(CheckFile(path, not relative.startswith(OUTPUT_EXEMPT_PREFIXES),
                                  relative not in ERROR_EXEMPT_FILES))
    findings.sort(key=lambda finding: (finding[0], finding[1]))
    for path, line, kind, message in findings:
        print(f"{os.path.relpath(path)}:{line}: [{kind}] {message}")
    if findings:
        print(f"\n{len(findings)} finding(s). See \"Terminal output\" and \"Error messages\" in "
              "AGENTS.md.")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
