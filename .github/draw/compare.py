#!/usr/bin/env python3
"""Compares the results of a DRAW run with the expected ones, case by case.

compare.py <tests.log> <expected.tsv> <flaky.txt> <results.tsv>

Writes the run's results to results.tsv, prints a summary in Markdown, and exits with 1 if a case differs that
flaky.txt doesn't list. To accept the differences, commit results.tsv as expected.tsv.

A case's result is its status with the reason, as testgrid gives them. A number that changes within a case's
tolerance, or inside a problem the case knows of, leaves the result as it was: such a change isn't seen here.
"""
import re
import sys
from collections import Counter
from pathlib import Path

CASE = re.compile(r"^CASE\s+(\S+\s+\S+\s+[^\s:]+)\s*:\s*(\w.*?)\s*$")


def read_tsv(path):
    lines = path.read_text(encoding="utf-8").splitlines() if path.exists() else []
    return dict(line.split("\t", 1) for line in lines if line)


def main():
    log, expected_file, flaky_file, results_file = map(Path, sys.argv[1:])

    results = {}
    for line in log.read_text(encoding="utf-8", errors="replace").splitlines():
        if match := CASE.match(line):
            results[" ".join(match[1].split())] = match[2].replace("\t", " ")
    if not results:
        sys.exit(f"No results in {log}")
    results_file.write_text("".join(f"{case}\t{results[case]}\n" for case in sorted(results)), encoding="utf-8")

    statuses = Counter(result.split()[0] for result in results.values())
    ran = len(results) - statuses["SKIPPED"]
    print("## DRAW tests\n")
    print(f"**{ran} cases ran**, {statuses['SKIPPED']} skipped: "
          + ", ".join(f"{n} {status}" for status, n in statuses.most_common() if status != "SKIPPED") + "\n")

    expected = read_tsv(expected_file)
    if not expected:
        print(f"Nothing to compare with: there is no `{expected_file}`.")
        return 0

    flaky = {line.split("#")[0].strip() for line in flaky_file.read_text(encoding="utf-8").splitlines()} - {""}
    differ = [(case, expected.get(case, "(no such case)"), results.get(case, "(did not run)"))
              for case in sorted(expected.keys() | results.keys()) if expected.get(case) != results.get(case)]
    new = [row for row in differ if row[0] not in flaky]
    for title, rows in (("differ from the expected results", new),
                        ("differ, but are known to change by chance", [row for row in differ if row[0] in flaky])):
        print(f"**{len(rows)} cases {title}**\n")
        if rows:
            print("| Case | Expected | Now |\n|---|---|---|")
            for row in rows:
                print("| " + " | ".join(cell.replace("|", "\\|") for cell in row) + " |")
            print()
    return 1 if new else 0


if __name__ == "__main__":
    sys.exit(main())
