"""TEMPORARY, never part of the pull request: compares lifted-over ClinVar variants with ClinVar's own GRCh38 entries, with the real packages."""

import collections
import gzip
import hashlib
import json
import random
import warnings
from pathlib import Path

import pytest
from agct import Assembly, get_converter, get_refget_id_from_seqinfo, get_seqinfo_from_refget_id
from agct.seqref_registry import Chromosome
from ga4gh.core import ga4gh_identify
from ga4gh.vrs import models, normalize
from ga4gh.vrs.dataproxy import _DataProxy

from anyvar.mapping import liftover

DATA = json.loads(gzip.open(Path(__file__).parents[2] / "data" / "tmp_clinvar.json.gz").read())
CHROM = {str(c): c for c in Chromosome}


class Proxy(_DataProxy):
    def get_sequence(self, identifier, start=None, end=None):
        a, c = get_seqinfo_from_refget_id(identifier.split(":")[1])
        for chrom, i, s in DATA["sequences"][a.value]:
            if chrom == str(c) and i <= start and end <= i + len(s):
                return s[start - i : end - i]
        raise LookupError((a, c, start, end))

    def get_metadata(self, identifier):
        return {"length": 250_000_000, "aliases": [identifier]}


class Store:
    def add_objects(self, objects):
        pass

    def add_mapping(self, mapping):
        pass


DP = Proxy()


def identified(v):
    v = v.model_copy(deep=True)
    v.id = v.digest = v.location.id = v.location.digest = None
    ga4gh_identify(v.location, in_place="always")
    ga4gh_identify(v, in_place="always")
    return v


def allele(genome, desc):
    chrom, pos, change = desc.split(":")
    ref, alt = change.split(">")
    p, ac = int(pos) - 1, get_refget_id_from_seqinfo(Assembly(genome), CHROM[chrom])
    assert DP.get_sequence("ga4gh:" + ac, p, p + len(ref)) == ref
    while ref != alt and ref and alt and ref[0] == alt[0]:
        ref, alt, p = ref[1:], alt[1:], p + 1
    location = models.SequenceLocation(sequenceReference=models.SequenceReference(refgetAccession=ac), start=p, end=p + len(ref))
    return identified(normalize(models.Allele(location=location, state=models.LiteralSequenceExpression(sequence=alt)), DP))


def digest(lines):
    """the same digest as with my stand-in means: the same result for every single variant"""
    return hashlib.sha256("\n".join(lines).encode()).hexdigest()[:16]


@pytest.mark.parametrize(("source", "target"), [("hg19", "hg38"), ("hg38", "hg19")])
@pytest.mark.ci_ok
def test_clinvar(source, target):
    n, lines = collections.Counter(), []
    for name, old, new in DATA["variants"]:
        here, there = (old, new) if source == "hg19" else (new, old)
        if here is None:
            continue
        try:
            a = allele(source, here)
        except (AssertionError, LookupError):
            n["skipped"] += 1
            continue
        try:
            b = allele(target, there) if there else None
        except (AssertionError, LookupError):
            b = None
        place = ""
        try:
            lifted = liftover.liftover_variant(a).location
            place = f"{lifted.start}-{lifted.end}"
            r = liftover.liftover_and_register_variant(a, Store(), DP)
        except liftover.LiftoverError as e:
            outcome = "refused " + type(e).__name__
        except LookupError:
            outcome = "another place, outside the windows"
        else:
            if b is None:
                outcome = "no entry there"
            elif r.id == b.id:
                outcome = "same"
            elif identified(r).id == b.id:
                outcome = "same, ID outdated"
            elif (r.location.start, r.location.end) == (b.location.start, b.location.end):
                outcome = "same place, other form"
            else:
                outcome = "another place"
        n[outcome] += 1
        lines.append(f"{name} {outcome} {place}")
    warnings.warn(f"CLINVAR {source} to {target} {dict(sorted(n.items()))} {digest(lines)}", stacklevel=1)


@pytest.mark.ci_ok
def test_random():
    """200,000 random alleles: what the converter says and what liftover_variant does with it"""
    random.seed(20261230)
    n, lines = collections.Counter(), []
    conv = {Assembly.HG19: get_converter(Assembly.HG19, Assembly.HG38), Assembly.HG38: get_converter(Assembly.HG38, Assembly.HG19)}
    chroms = [c for c in Chromosome if str(c)[3:].isdigit() or str(c)[3:] in ("X", "Y")]
    for _ in range(200_000):
        a, c = random.choice(list(conv)), random.choice(chroms)
        s = random.randrange(1, 46_000_000)
        width = random.choice([0, 1, 1, 2, 30])
        ac = get_refget_id_from_seqinfo(a, c)
        v = models.Allele(location=models.SequenceLocation(sequenceReference=models.SequenceReference(refgetAccession=ac), start=s, end=s + width), state=models.LiteralSequenceExpression(sequence="ACG"))
        r = conv[a].convert_coordinate(str(c), s, s)
        kind = f"{len(r)} results" if len(r) != 1 else ("same chromosome " if r[0].chrom == str(c) else "other sequence ") + str(r[0].strand)
        try:
            lines.append(liftover.liftover_variant(v).id)
            n[kind + ": allele"] += 1
        except liftover.LiftoverError as e:
            lines.append(type(e).__name__)
            n[kind + ": " + type(e).__name__] += 1
    warnings.warn(f"RANDOM {dict(sorted(n.items()))} {digest(lines)}", stacklevel=1)


@pytest.mark.ci_ok
def test_facts():
    """the single places named in the text of the pull request"""
    old, new = get_converter(Assembly.HG19, Assembly.HG38), get_converter(Assembly.HG38, Assembly.HG19)
    out = [(name, p, [(r.chrom, r.start, str(r.strand)) for r in c.convert_coordinate(chrom, p, p)]) for name, c, chrom, ps in (("37", old, "chr1", (148328576, 148328578, 148015667, 148015668, 145416613, 145416614)), ("38", new, "chr1", (120824102, 120824103)), ("38", new, "chr22", (15528170, 15528171))) for p in ps]
    location = models.SequenceLocation(sequenceReference=models.SequenceReference(refgetAccession=get_refget_id_from_seqinfo(Assembly.HG19, CHROM["chr1"])), start=148015667, end=148015668)
    example = identified(models.Allele(location=location, state=models.LiteralSequenceExpression(sequence="A")))
    r = liftover.liftover_variant(example)
    out.append(("example of agct#56", r.location.start, r.location.end, r.state.sequence.root))
    try:
        liftover.liftover_and_register_variant(example, Store(), DP)
        out.append("registered")
    except liftover.LiftoverError as e:
        out.append("registration: " + type(e).__name__)
    warnings.warn(f"FACTS {out}", stacklevel=1)
