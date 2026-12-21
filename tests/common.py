# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

# Fixtures must never carry a real dependency version. A literal that looks
# like one invites the next person to "keep it current", which is how an
# oncoref version pin ended up asserted in test_cta_admission and broke on
# every upstream bump. This sentinel is obviously not a real release.
STUB_ONCOREF_VERSION = "0.0.0-test"


def with_source_evidence(antigen, sample_id="sample"):
    """Supply explicit fixture decisions for a locus or splice junction."""
    from dataclasses import replace
    from vaxrank import (
        AminoAcidInterval, AntigenOrigin, GenomicEndpoint, JunctionOrigin,
        TargetableMask, TumorSpecificityAttestation, TumorSpecificityEvidence,
    )

    if antigen.kind not in ("ERV", "splice"):
        return antigen
    evidence = TumorSpecificityEvidence(
        evidence_kind="tumor_specific_expression", evidence_source="fixture expression review",
        evidence_version="fixture-v1", patient_specific=True, passed=True,
        subject_id=antigen.source_identifier, sample_id=sample_id)
    records = (evidence,)
    if antigen.kind == "splice":
        records += (replace(evidence, evidence_kind="splice_cause",
                            evidence_source="fixture somatic splice donor variant"),)
        junction = JunctionOrigin(
            GenomicEndpoint("12", 49128764, "+"), GenomicEndpoint("12", 49185745, "+"),
            protein_intervals=((4, 5),))
        antigen = replace(antigen, origin=AntigenOrigin(rna_product="splice", junctions=(junction,)),
                          targetable_mask=TargetableMask((AminoAcidInterval(4, 5),)))
    return replace(antigen, tumor_specificity=TumorSpecificityAttestation(
        status="admitted", evidence_kind="synthetic_fixture", evidence_source="test",
        patient_specific=True, evidence_records=records, rationale_code="test_only"))


def ok_(a, s=None):
    if s is None:
        assert a
    else:
        assert a, s

def eq_(a, b, s=None):
    if s is None:
        assert a == b
    else:
        assert a == b, s

def neq_(a, b, s=None):
    if s is None:
        assert a != b
    else:
        assert a != b, s

def gt_(a, b, s=None):
    if s is None:
        assert a > b
    else:
        assert a > b, s

def lt_(a, b, s=None):
    if s is None:
        assert a < b
    else:
        assert a < b, s

def gte_(a, b, s=None):
    if s is None:
        assert a >= b
    else:
        assert a >= b, s

def lte_(a, b, s=None):
    if s is None:
        assert a <= b
    else:
        assert a <= b, s

def almost_eq_(a, b, tol=1e-6, s=None):
    if s is None:
        assert abs(a - b) < tol
    else:
        assert abs(a - b) < tol, s
