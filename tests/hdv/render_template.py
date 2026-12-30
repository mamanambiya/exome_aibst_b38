#!/usr/bin/env python3
"""Render a Nextflow python template into a runnable script.

Nextflow's template engine un-escapes one level of backslashes and
interpolates ${...}.  We do the same so the template can be run
standalone against a hand-made fixture.
"""

import re
import sys

src = open(sys.argv[1]).read()
# ${name} placeholders become empty strings; the CLI args override them.
src = re.sub(r"\$\{[^}]*\}", "", src)
src = src.replace("\\\\", "\\")
open(sys.argv[2], "w").write(src)
print(f"rendered {sys.argv[1]} -> {sys.argv[2]}")
