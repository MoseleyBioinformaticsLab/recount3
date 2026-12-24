# Copyright (c) 2026, Alexander Alsalihi, Robert M. Flight, Hunter N.B. Moseley.
# All rights reserved.
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are met:
#
# * Redistributions of source code must retain the above copyright notice, this
#   list of conditions and the following disclaimer.
# * Redistributions in binary form must reproduce the above copyright notice,
#   this list of conditions and the following disclaimer in the documentation
#   and/or other materials provided with the distribution.
# * All advertising materials mentioning features or use of this software must
#   display the following acknowledgement: This product includes software
#   developed by the copyright holder.
# * Neither the name of the copyright holder nor the names of its contributors
#   may be used to endorse or promote products derived from this software
#   without specific prior written permission.
# * If the source code is used in a published work, then proper citation of the
#   source code must be included with the published work.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS AS IS AND
# ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
# WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
# DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDERS OR CONTRIBUTORS BE LIABLE
# FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
# DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
# SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
# CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
# OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
# OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
#
"""Defaults and annotation names shared by the Python API and the CLI.

Keeping these values apart from the functions that use them lets the
command-line parser show them without importing pandas.
"""

from __future__ import annotations

from typing import Final, TYPE_CHECKING

if TYPE_CHECKING:  # pragma: no cover
    from recount3 import types as r3_types

_DEFAULT_GENOMIC_UNITS = ("gene", "exon")
_DEFAULT_JUNCTION_TYPE = "ALL"
_DEFAULT_JUNCTION_EXTENSION = "MM"
_DEFAULT_PROJECT_JUNCTIONS = (_DEFAULT_JUNCTION_EXTENSION,)
_DEFAULT_COLLECTION_JUNCTIONS: tuple[str, ...] = ()
_DEFAULT_ANNOTATIONS = "default"
_DEFAULT_INCLUDE_METADATA = True
_DEFAULT_INCLUDE_BIGWIG = False

# Annotation file codes from https://rna.recount.bio/docs/raw-files.html (§6.2).
_ANNOTATION_NAME_TO_EXT: Final = {
    "human": {
        "gencode_v26": "G026",
        "gencode_v29": "G029",
        "fantom6_cat": "F006",
        "refseq": "R109",
        "ercc": "ERCC",
        "sirv": "SIRV",
    },
    "mouse": {"gencode_v23": "M023"},
}
_DEFAULT_ANNOTATION_EXT: Final = {
    "human": _ANNOTATION_NAME_TO_EXT["human"]["gencode_v26"],
    "mouse": _ANNOTATION_NAME_TO_EXT["mouse"]["gencode_v23"],
}
_ANNOTATION_EXT_TO_NAME: Final = {
    org: {ext: name for name, ext in mapping.items()}
    for org, mapping in _ANNOTATION_NAME_TO_EXT.items()
}

_DEFAULT_ASSAY_NAME = "raw_counts"
_DEFAULT_JOIN_POLICY = "inner"
_DEFAULT_METADATA_JOIN = "inner"
_DEFAULT_COMPATIBILITY: r3_types.CompatibilityMode = "family"
