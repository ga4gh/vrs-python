import pytest
from pydantic import ValidationError

from ga4gh.core import (
    PrevVrsVersion,
    VrsObjectIdentifierIs,
    ga4gh_digest,
    ga4gh_identify,
    ga4gh_serialize,
    is_curie_type,
    is_pydantic_instance,
    pydantic_copy,
    sha512t24u,
    use_ga4gh_compute_identifier_when,
)
from ga4gh.core.pydantic import get_pydantic_root
from ga4gh.vrs import models, vrs_deref, vrs_enref

allele_dict = {
    "location": {
        "end": 55181320,
        "start": 55181319,
        "sequenceReference": {
            "type": "SequenceReference",
            "refgetAccession": "SQ.F-LrLMe1SRpfUZHkQmvkVKFEGaoDeHul",
        },
        "type": "SequenceLocation",
    },
    "state": {"sequence": "T", "type": "LiteralSequenceExpression"},
    "type": "Allele",
}

a = models.Allele(**allele_dict)

allele_383650_dict = {
    "type": "Allele",
    "digest": "SZIS2ua7AL-0YgUTAqyBsFPYK3vE8h_d",
    "id": "ga4gh:VA.SZIS2ua7AL-0YgUTAqyBsFPYK3vE8h_d",
    "location": {
        "id": "ga4gh:SL.TaoXEhpHvA6SdilBUO-AX00YDARv9Uoe",
        "digest": "TaoXEhpHvA6SdilBUO-AX00YDARv9Uoe",
        "type": "SequenceLocation",
        "sequenceReference": {
            "type": "SequenceReference",
            "refgetAccession": "SQ.KEO-4XBcm1cxeo_DIQ8_ofqGUkp4iZhI",
        },
        "start": 128325834,
        "end": 128325835,
    },
    "state": {"type": "LiteralSequenceExpression", "sequence": "T"},
}
allele_417816_dict = {
    "type": "Allele",
    "location": {
        "type": "SequenceLocation",
        "sequenceReference": {
            "type": "SequenceReference",
            "refgetAccession": "SQ.KEO-4XBcm1cxeo_DIQ8_ofqGUkp4iZhI",
        },
        "start": 128325809,
        "end": 128325810,
    },
    "state": {"type": "LiteralSequenceExpression", "sequence": "T"},
}
allele_280320_dict = {
    "type": "Allele",
    "location": {
        "type": "SequenceLocation",
        "sequenceReference": {
            "type": "SequenceReference",
            "refgetAccession": "SQ.KEO-4XBcm1cxeo_DIQ8_ofqGUkp4iZhI",
        },
        "start": 128322879,
        "end": 128322891,
    },
    "state": {"type": "LiteralSequenceExpression", "sequence": "G"},
}
allele_383650 = models.Allele(**allele_383650_dict)
allele_417816 = models.Allele(**allele_417816_dict)
allele_280320 = models.Allele(**allele_280320_dict)

cpb_431012_dict = {
    "type": "CisPhasedBlock",
    "members": [allele_383650_dict, allele_417816_dict],
}
cpb_431012 = models.CisPhasedBlock(**cpb_431012_dict)


@pytest.mark.parametrize(
    ("vrs_model", "expected_err_msg"),
    [
        (lambda: models.Range(root=[None, None]), "Must provide at least one integer."),
        (
            lambda: models.Range(root=[2, 1]),
            "The first integer must be less than or equal to the second integer.",
        ),
        (
            lambda: models.SequenceLocation(
                sequenceReference=allele_280320.location.sequenceReference, start=-1
            ),
            "The minimum value of `start` is 0.",
        ),
        (
            lambda: models.SequenceLocation(
                sequenceReference=allele_280320.location.sequenceReference, end=[-1, 0]
            ),
            "The minimum value of `end` is 0.",
        ),
    ],
)
def test_model_validation_errors(vrs_model, expected_err_msg):
    """Test that invalid VRS models raise errors"""
    with pytest.raises(ValueError, match=expected_err_msg):
        vrs_model()


def test_vr():
    assert a.model_dump(exclude_none=True) == allele_dict
    assert is_pydantic_instance(a)
    assert is_pydantic_instance(a.location)
    assert is_pydantic_instance(a.location.sequenceReference)

    # Sequence Reference
    seqref = a.location.sequenceReference
    seqref_serialized = ga4gh_serialize(seqref)
    assert (
        seqref_serialized
        == b'{"refgetAccession":"SQ.F-LrLMe1SRpfUZHkQmvkVKFEGaoDeHul","type":"SequenceReference"}'
    )
    assert ga4gh_digest(seqref) is None
    assert ga4gh_identify(seqref) is None

    # Location
    loc = a.location
    loc_serialized = ga4gh_serialize(loc)
    assert (
        loc_serialized
        == b'{"end":55181320,"sequenceReference":{"refgetAccession":"SQ.F-LrLMe1SRpfUZHkQmvkVKFEGaoDeHul","type":"SequenceReference"},"start":55181319,"type":"SequenceLocation"}'
    )
    assert sha512t24u(loc_serialized) == "_G2K0qSioM74l_u3OaKR0mgLYdeTL7Xd"
    assert ga4gh_digest(loc) == "_G2K0qSioM74l_u3OaKR0mgLYdeTL7Xd"
    assert ga4gh_identify(loc) == "ga4gh:SL._G2K0qSioM74l_u3OaKR0mgLYdeTL7Xd"

    # Allele
    allele_serialized = ga4gh_serialize(a)
    assert (
        allele_serialized
        == b'{"location":"_G2K0qSioM74l_u3OaKR0mgLYdeTL7Xd","state":{"sequence":"T","type":"LiteralSequenceExpression"},"type":"Allele"}'
    )
    assert sha512t24u(allele_serialized) == "Hy2XU_-rp4IMh6I_1NXNecBo8Qx8n0oE"
    assert ga4gh_digest(a) == "Hy2XU_-rp4IMh6I_1NXNecBo8Qx8n0oE"
    assert ga4gh_identify(a) == "ga4gh:VA.Hy2XU_-rp4IMh6I_1NXNecBo8Qx8n0oE"

    with pytest.raises(ValidationError):
        models.Allele(
            type="Allele",
            location={
                "type": "SequenceLocation",
                "sequenceReference": {
                    "type": "SequenceReference",
                    # refgetAccession can't include a namespace prefix
                    "refgetAccession": "ga4gh:SQ.KEO-4XBcm1cxeo_DIQ8_ofqGUkp4iZhI",
                },
                "start": 128325834,
                "end": 128325835,
            },
            state={"type": "LiteralSequenceExpression", "sequence": "T"},
        )
    with pytest.raises(ValidationError):
        models.Allele(
            type="Allele",
            location={
                "type": "SequenceLocation",
                "sequenceReference": {
                    "type": "SequenceReference",
                    "refgetAccession": "SQ.KEO-4XBcm1cxeo_DIQ8_ofqGUkp4iZhI",
                },
                "start": 128325834,
                "end": 128325835,
            },
            state={"type": "LiteralSequenceExpression", "sequence": "T"},
            digest="ga4gh:734G5mtNwe40do8F6GKuqQP4QxyjBqVp",
        )


def test_cpb():
    assert cpb_431012.model_dump(exclude_none=True) == cpb_431012_dict
    assert is_pydantic_instance(cpb_431012)
    cpb_serialized = ga4gh_serialize(cpb_431012)
    assert (
        cpb_serialized
        == b'{"members":["SZIS2ua7AL-0YgUTAqyBsFPYK3vE8h_d","TKhpDsfclpSXpn6BjTLViB_ceqRerOd2"],"type":"CisPhasedBlock"}'
    )
    assert sha512t24u(cpb_serialized) == "x8GH5G73cPMs37jy1-9mJjWynu324rxI"
    assert ga4gh_digest(cpb_431012) == "x8GH5G73cPMs37jy1-9mJjWynu324rxI"
    assert ga4gh_identify(cpb_431012) == "ga4gh:CPB.x8GH5G73cPMs37jy1-9mJjWynu324rxI"


def test_identify_in_place_never_does_not_mutate():
    """ga4gh_identify(..., in_place="never") must not mutate the input object.

    Regression test for https://github.com/ga4gh/vrs-python/issues/440:
    digest computation used to set `digest` fields on the object and its
    nested identifiable objects even when in_place="never".
    """
    allele = models.Allele(**allele_dict)
    before = allele.model_dump_json(exclude_none=True)
    assert allele.digest is None
    assert allele.location.digest is None

    obj_id = ga4gh_identify(allele, in_place="never")

    assert obj_id == "ga4gh:VA.Hy2XU_-rp4IMh6I_1NXNecBo8Qx8n0oE"
    assert allele.id is None
    assert allele.digest is None
    assert allele.location.digest is None
    assert allele.model_dump_json(exclude_none=True) == before


def test_identify_in_place_modes_still_mutate():
    """Sanity check: in_place="default"/"always" keep their mutating behavior."""
    allele = models.Allele(**allele_dict)
    assert (
        ga4gh_identify(allele, in_place="default")
        == "ga4gh:VA.Hy2XU_-rp4IMh6I_1NXNecBo8Qx8n0oE"
    )
    assert allele.id == "ga4gh:VA.Hy2XU_-rp4IMh6I_1NXNecBo8Qx8n0oE"

    allele = models.Allele(**allele_dict)
    assert (
        ga4gh_identify(allele, in_place="always")
        == "ga4gh:VA.Hy2XU_-rp4IMh6I_1NXNecBo8Qx8n0oE"
    )
    assert allele.id == "ga4gh:VA.Hy2XU_-rp4IMh6I_1NXNecBo8Qx8n0oE"


def test_identify_never_reuses_cached_digest_unless_recompute():
    """in_place "never" and "always" agree when a cached digest is stale.

    Changing state after a digest is stored must not change the identifier
    unless recompute is requested. "never" leaves the object unchanged for
    both recompute values.
    """
    allele = models.Allele(**allele_dict)
    original_id = allele.get_or_create_ga4gh_identifier(in_place="always")
    assert original_id == "ga4gh:VA.Hy2XU_-rp4IMh6I_1NXNecBo8Qx8n0oE"
    assert allele.digest is not None
    assert allele.location.digest is not None

    allele.state = models.LiteralSequenceExpression(sequence="G")
    before = allele.model_dump_json(exclude_none=True)
    cached = allele.model_copy(deep=True)

    never_cached_id = allele.get_or_create_ga4gh_identifier(
        in_place="never", recompute=False
    )
    always_cached_id = cached.get_or_create_ga4gh_identifier(
        in_place="always", recompute=False
    )
    assert never_cached_id == always_cached_id == original_id
    assert ga4gh_identify(allele, in_place="never") == original_id
    assert allele.model_dump_json(exclude_none=True) == before

    recomputed = allele.model_copy(deep=True)
    never_recomputed_id = allele.get_or_create_ga4gh_identifier(
        in_place="never", recompute=True
    )
    always_recomputed_id = recomputed.get_or_create_ga4gh_identifier(
        in_place="always", recompute=True
    )
    fresh = models.Allele(
        type="Allele",
        location=allele_dict["location"],
        state={"type": "LiteralSequenceExpression", "sequence": "G"},
    )
    fresh_id = fresh.get_or_create_ga4gh_identifier(in_place="always")
    assert never_recomputed_id == always_recomputed_id == fresh_id
    assert never_recomputed_id != original_id
    assert allele.model_dump_json(exclude_none=True) == before
    assert allele.digest == "Hy2XU_-rp4IMh6I_1NXNecBo8Qx8n0oE"
    assert allele.id == original_id
    assert recomputed.digest != allele.digest
    assert recomputed.id == always_recomputed_id


def test_comparison_does_not_mutate():
    """Comparing and sorting alleles leaves both alleles and their locations unchanged."""
    # The computed digests start with T and V, respectively.
    first = models.Allele(**allele_417816_dict)
    second = models.Allele(**allele_280320_dict)
    alleles = [second, first]
    before = [allele.model_dump_json() for allele in alleles]

    assert first < second
    assert sorted(alleles) == [first, second]

    assert [allele.model_dump_json() for allele in alleles] == before
    for allele in alleles:
        assert allele.digest is None
        assert allele.location.digest is None


def test_cis_phased_block_store_false_sorts_without_mutating():
    """CisPhasedBlock store=False keeps member sorting and writes no digests."""
    # 417816's digest sorts after 383650's. Pass them in reverse so sorting
    # has to move the cached digest ahead of the computed one.
    block = models.CisPhasedBlock(members=[allele_417816_dict, allele_383650_dict])
    before = block.model_dump_json(exclude_none=True)
    expected_members = [
        "SZIS2ua7AL-0YgUTAqyBsFPYK3vE8h_d",
        "TKhpDsfclpSXpn6BjTLViB_ceqRerOd2",
    ]

    unstored = block.ga4gh_serialize(store=False)
    stored = block.model_copy(deep=True).ga4gh_serialize(store=True)
    assert unstored == stored
    assert unstored["members"] == expected_members
    assert block.model_dump_json(exclude_none=True) == before
    assert block.members[0].digest is None
    assert block.members[0].location.digest is None

    never_id = block.get_or_create_ga4gh_identifier(in_place="never")
    always_id = block.model_copy(deep=True).get_or_create_ga4gh_identifier(
        in_place="always"
    )
    assert never_id == always_id == "ga4gh:CPB.x8GH5G73cPMs37jy1-9mJjWynu324rxI"
    assert block.model_dump_json(exclude_none=True) == before
    assert block.digest is None


@pytest.mark.parametrize("operation", [ga4gh_digest, ga4gh_serialize])
def test_ga4gh_store_false(operation):
    allele = models.Allele(**allele_dict)
    before = allele.model_dump_json(exclude_none=True)
    stored = allele.model_copy(deep=True)

    assert operation(allele, store=False) == operation(stored)
    assert allele.model_dump_json(exclude_none=True) == before
    assert stored.location.digest is not None


def test_ga4gh_iri():
    iri = models.iriReference.model_construct(
        "ga4gh:VA.Hy2XU_-rp4IMh6I_1NXNecBo8Qx8n0oE"
    )
    assert is_curie_type(iri)
    assert iri.root == pydantic_copy(iri).root
    assert ga4gh_serialize(iri) == b'"Hy2XU_-rp4IMh6I_1NXNecBo8Qx8n0oE"'
    assert ga4gh_serialize(iri, store=False) == ga4gh_serialize(iri)


def test_enref():
    object_store = {}
    allele_383650.get_or_create_ga4gh_identifier()
    allele_383650_enreffed = vrs_enref(allele_383650, object_store=object_store)
    orig_no_loc = allele_383650.model_dump().copy()
    orig_no_loc.pop("location")
    actual_no_loc = allele_383650_enreffed.model_dump().copy()
    actual_no_loc.pop("location")
    assert actual_no_loc == orig_no_loc, (
        "Original and enreffed match except for enreffed field"
    )
    assert (
        allele_383650_enreffed.location == "ga4gh:SL.TaoXEhpHvA6SdilBUO-AX00YDARv9Uoe"
    )
    assert allele_383650_enreffed.model_dump(exclude_none=True) == {
        "digest": "SZIS2ua7AL-0YgUTAqyBsFPYK3vE8h_d",
        "id": "ga4gh:VA.SZIS2ua7AL-0YgUTAqyBsFPYK3vE8h_d",
        "type": "Allele",
        "location": "ga4gh:SL.TaoXEhpHvA6SdilBUO-AX00YDARv9Uoe",
        "state": {"type": "LiteralSequenceExpression", "sequence": "T"},
    }

    dereffed = vrs_deref(allele_383650_enreffed, object_store=object_store)
    assert dereffed.location.model_dump(exclude_none=True) == {
        "digest": "TaoXEhpHvA6SdilBUO-AX00YDARv9Uoe",
        "id": "ga4gh:SL.TaoXEhpHvA6SdilBUO-AX00YDARv9Uoe",
        "type": "SequenceLocation",
        "sequenceReference": {
            "type": "SequenceReference",
            "refgetAccession": "SQ.KEO-4XBcm1cxeo_DIQ8_ofqGUkp4iZhI",
        },
        "start": 128325834,
        "end": 128325835,
    }
    assert dereffed.location.model_dump(
        exclude_none=True
    ) == allele_383650.location.model_dump(exclude_none=True)
    assert dereffed.model_dump() == allele_383650.model_dump()


def test_enref2():
    object_store = {}
    a = {
        "type": "Allele",
        "id": "ga4gh:VA.LDzK5JahEZG2Ua_5itDtVV8v3O1ptTgI",
        "digest": "LDzK5JahEZG2Ua_5itDtVV8v3O1ptTgI",
        "location": {
            "id": "ga4gh:SL.wIlaGykfwHIpPY2Fcxtbx4TINbbODFVz",
            "digest": "wIlaGykfwHIpPY2Fcxtbx4TINbbODFVz",
            "type": "SequenceLocation",
            "sequenceReference": {
                "type": "SequenceReference",
                "refgetAccession": "SQ.IIB53T8CNeJJdUqzn9V_JnRtQadwWCbl",
            },
            "start": 44908821,
            "end": 44908822,
        },
        "state": {"type": "LiteralSequenceExpression", "sequence": "T"},
    }
    vo_a = models.Allele(**a)
    a_enreffed = vrs_enref(vo_a, object_store=object_store)
    orig_no_loc = vo_a.model_dump().copy()
    orig_no_loc.pop("location")
    actual_no_loc = a_enreffed.model_dump().copy()
    actual_no_loc.pop("location")
    assert orig_no_loc == actual_no_loc, (
        "Original and enreffed match except for enreffed field"
    )
    assert a_enreffed.location == "ga4gh:SL.wIlaGykfwHIpPY2Fcxtbx4TINbbODFVz"
    assert a_enreffed.model_dump(exclude_none=True) == {
        "id": "ga4gh:VA.LDzK5JahEZG2Ua_5itDtVV8v3O1ptTgI",
        "digest": "LDzK5JahEZG2Ua_5itDtVV8v3O1ptTgI",
        "type": "Allele",
        "location": "ga4gh:SL.wIlaGykfwHIpPY2Fcxtbx4TINbbODFVz",
        "state": {"type": "LiteralSequenceExpression", "sequence": "T"},
    }


def test_class_refatt_map():
    class_refatt_map_expected = {
        "Allele": ["location"],
        "CisPhasedBlock": ["members"],
        "CopyNumberCount": ["location"],
        "CopyNumberChange": ["location"],
        "DerivativeMolecule": ["components"],
        "Adjacency": ["adjoinedSequences"],
        "TraversalBlock": ["component"],
        "Terminus": ["location"],
    }
    assert class_refatt_map_expected == models.class_refatt_map


def test_compute_identifiers_when():
    a = {
        "type": "Allele",
        "location": {
            "type": "SequenceLocation",
            "sequenceReference": {
                "type": "SequenceReference",
                "refgetAccession": "SQ.jdEWLvLvT8827O59m1Agh5H3n6kTzBsJ",
            },
            "start": 44908821,
            "end": 44908822,
        },
        "state": {"type": "LiteralSequenceExpression", "sequence": "T"},
    }
    correct_id = "ga4gh:VA.NRUtY5Jcoevxr0tIgbNa-oIFm-Gv4qas"
    syntax_valid_id = "ga4gh:VA.39eae078d9bb30da2a5c5d1969cb1472"
    syntax_invalid_id = "ga4gh:12345"

    # when id property is missing
    vo_a = models.Allele(**a)
    assert ga4gh_identify(vo_a, in_place="never") == correct_id
    with use_ga4gh_compute_identifier_when(VrsObjectIdentifierIs.ANY):
        assert ga4gh_identify(vo_a, in_place="never") == correct_id
    with use_ga4gh_compute_identifier_when(VrsObjectIdentifierIs.GA4GH_INVALID):
        assert ga4gh_identify(vo_a, in_place="never") == correct_id
    with use_ga4gh_compute_identifier_when(VrsObjectIdentifierIs.MISSING):
        assert ga4gh_identify(vo_a, in_place="never") == correct_id

    # when id property is none
    a["id"] = None
    vo_a = models.Allele(**a)
    assert ga4gh_identify(vo_a, in_place="never") == correct_id
    with use_ga4gh_compute_identifier_when(VrsObjectIdentifierIs.ANY):
        assert ga4gh_identify(vo_a, in_place="never") == correct_id
    with use_ga4gh_compute_identifier_when(VrsObjectIdentifierIs.GA4GH_INVALID):
        assert ga4gh_identify(vo_a, in_place="never") == correct_id
    with use_ga4gh_compute_identifier_when(VrsObjectIdentifierIs.MISSING):
        assert ga4gh_identify(vo_a, in_place="never") == correct_id

    # when id property is blank
    a["id"] = ""
    vo_a = models.Allele(**a)
    assert ga4gh_identify(vo_a, in_place="never") == correct_id
    with use_ga4gh_compute_identifier_when(VrsObjectIdentifierIs.ANY):
        assert ga4gh_identify(vo_a, in_place="never") == correct_id
    with use_ga4gh_compute_identifier_when(VrsObjectIdentifierIs.GA4GH_INVALID):
        assert ga4gh_identify(vo_a, in_place="never") == correct_id
    with use_ga4gh_compute_identifier_when(VrsObjectIdentifierIs.MISSING):
        assert ga4gh_identify(vo_a, in_place="never") == correct_id

    # when id property is syntactically invalid
    a["id"] = syntax_invalid_id
    vo_a = models.Allele(**a)
    assert ga4gh_identify(vo_a, in_place="never") == correct_id
    with use_ga4gh_compute_identifier_when(VrsObjectIdentifierIs.ANY):
        assert ga4gh_identify(vo_a, in_place="never") == correct_id
    with use_ga4gh_compute_identifier_when(VrsObjectIdentifierIs.GA4GH_INVALID):
        assert ga4gh_identify(vo_a, in_place="never") == correct_id
    with use_ga4gh_compute_identifier_when(VrsObjectIdentifierIs.MISSING):
        assert ga4gh_identify(vo_a, in_place="never") == syntax_invalid_id

    # when id property is syntactically valid
    a["id"] = syntax_valid_id
    vo_a = models.Allele(**a)
    assert ga4gh_identify(vo_a, in_place="never") == correct_id
    with use_ga4gh_compute_identifier_when(VrsObjectIdentifierIs.ANY):
        assert ga4gh_identify(vo_a, in_place="never") == correct_id
    with use_ga4gh_compute_identifier_when(VrsObjectIdentifierIs.GA4GH_INVALID):
        assert ga4gh_identify(vo_a, in_place="never") == syntax_valid_id
    with use_ga4gh_compute_identifier_when(VrsObjectIdentifierIs.MISSING):
        assert ga4gh_identify(vo_a, in_place="never") == syntax_valid_id

    # when id property is correct
    a["id"] = correct_id
    vo_a = models.Allele(**a)
    assert ga4gh_identify(vo_a, in_place="never") == correct_id
    assert ga4gh_identify(vo_a, in_place="never") is not correct_id
    with use_ga4gh_compute_identifier_when(VrsObjectIdentifierIs.ANY):
        assert ga4gh_identify(vo_a, in_place="never") == correct_id
        assert ga4gh_identify(vo_a, in_place="never") is not correct_id
    with use_ga4gh_compute_identifier_when(VrsObjectIdentifierIs.GA4GH_INVALID):
        assert ga4gh_identify(vo_a, in_place="never") == correct_id
        assert ga4gh_identify(vo_a, in_place="never") is correct_id
    with use_ga4gh_compute_identifier_when(VrsObjectIdentifierIs.MISSING):
        assert ga4gh_identify(vo_a, in_place="never") == correct_id
        assert ga4gh_identify(vo_a, in_place="never") is correct_id


def test_enref_list_attribute_with_references():
    """Enref keeps list items that are already references, as it does for single values"""
    object_store = {}
    enreffed = vrs_enref(cpb_431012, object_store=object_store)
    member_ids = [str(get_pydantic_root(m)) for m in enreffed.members]

    # Enref'ing an already enref'd object is a no-op for its references
    again = vrs_enref(enreffed, object_store=object_store)
    assert [str(get_pydantic_root(m)) for m in again.members] == member_ids

    # A mix of a reference and an inlined member
    mixed = models.CisPhasedBlock(
        members=[member_ids[0], cpb_431012.members[1].model_dump(exclude_none=True)]
    )
    mixed_enreffed = vrs_enref(mixed, object_store=object_store)
    assert [str(get_pydantic_root(m)) for m in mixed_enreffed.members] == member_ids

    bad = models.CisPhasedBlock(members=["refseq:NC_000001.11", member_ids[1]])
    with pytest.raises(TypeError, match="invalid identifier"):
        vrs_enref(bad, object_store=object_store)


def test_ga4gh_identify_recursive():
    loc_id = "ga4gh:SL._G2K0qSioM74l_u3OaKR0mgLYdeTL7Xd"
    allele_id = "ga4gh:VA.Hy2XU_-rp4IMh6I_1NXNecBo8Qx8n0oE"

    # not recursive: only the outermost object is identified
    allele = models.Allele(**allele_dict)
    assert ga4gh_identify(allele, in_place="always") == allele_id
    assert allele.id == allele_id
    assert allele.location.id is None

    # recursive: the location is identified too
    allele = models.Allele(**allele_dict)
    assert ga4gh_identify(allele, recursive=True) == allele_id
    assert allele.id == allele_id
    assert allele.location.id == loc_id
    assert allele.location.digest == loc_id.split(".")[1]

    # in_place="never" computes the IDs without setting them
    allele = models.Allele(**allele_dict)
    assert ga4gh_identify(allele, in_place="never", recursive=True) == allele_id
    assert allele.id is None
    assert allele.location.id is None

    # in_place="default" keeps existing IDs, in_place="always" replaces them
    other_loc_id = "ga4gh:SL.0123456789abcdef0123456789abcdef"
    allele = models.Allele(**allele_dict)
    allele.location.id = other_loc_id
    assert ga4gh_identify(allele, recursive=True) == allele_id
    assert allele.location.id == other_loc_id
    assert ga4gh_identify(allele, in_place="always", recursive=True) == allele_id
    assert allele.location.id == loc_id

    # the use_ga4gh_compute_identifier_when context applies to contained objects
    allele = models.Allele(**allele_dict)
    allele.location.id = other_loc_id
    with use_ga4gh_compute_identifier_when(VrsObjectIdentifierIs.MISSING):
        assert ga4gh_identify(allele, in_place="always", recursive=True) == allele_id
    assert allele.location.id == other_loc_id

    # as_version ignores other parameters
    allele = models.Allele(**allele_dict)
    assert (
        ga4gh_identify(allele, as_version=PrevVrsVersion.V1_3, recursive=True)
        == "ga4gh:VA.5Z7gWQGUuGAPe4Pw2_kJvnkhS2Q5jRhY"
    )
    assert allele.id is None
    assert allele.location.id is None


def test_ga4gh_identify_recursive_cpb():
    cpb = models.CisPhasedBlock(
        members=[
            allele_383650_dict,
            allele_417816_dict,
            "ga4gh:VA.Hy2XU_-rp4IMh6I_1NXNecBo8Qx8n0oE",
        ]
    )
    cpb_id = ga4gh_identify(cpb, recursive=True)
    assert cpb_id == cpb.id
    assert cpb.model_dump(exclude_none=True) == {
        "id": cpb_id,
        "digest": cpb_id.split(".")[1],
        "type": "CisPhasedBlock",
        "members": [
            allele_383650_dict,
            {
                **allele_417816_dict,
                "id": "ga4gh:VA.TKhpDsfclpSXpn6BjTLViB_ceqRerOd2",
                "digest": "TKhpDsfclpSXpn6BjTLViB_ceqRerOd2",
                "location": {
                    **allele_417816_dict["location"],
                    "id": "ga4gh:SL.KYxoEZ7E-frbN03t8K7e546-LJ-_NrKO",
                    "digest": "KYxoEZ7E-frbN03t8K7e546-LJ-_NrKO",
                },
            },
            "ga4gh:VA.Hy2XU_-rp4IMh6I_1NXNecBo8Qx8n0oE",
        ],
    }


def test_ga4gh_identify_recursive_derivative_molecule():
    seq_ref = {
        "type": "SequenceReference",
        "refgetAccession": "SQ.F-LrLMe1SRpfUZHkQmvkVKFEGaoDeHul",
    }
    adjacency_dict = {
        "type": "Adjacency",
        "adjoinedSequences": [
            {"type": "SequenceLocation", "sequenceReference": seq_ref, "end": 1000},
            {"type": "SequenceLocation", "sequenceReference": seq_ref, "start": 2000},
        ],
    }
    terminus_dict = {
        "type": "Terminus",
        "location": {
            "type": "SequenceLocation",
            "sequenceReference": seq_ref,
            "end": 3000,
        },
    }

    # contained objects are found through non-identifiable objects
    traversal_block = models.TraversalBlock(component=adjacency_dict)
    assert ga4gh_identify(traversal_block, recursive=True) is None
    adjacency = traversal_block.component
    assert adjacency.id == ga4gh_identify(
        models.Adjacency(**adjacency_dict), in_place="never"
    )
    for loc, loc_dict in zip(
        adjacency.adjoinedSequences, adjacency_dict["adjoinedSequences"], strict=True
    ):
        assert loc.id == ga4gh_identify(
            models.SequenceLocation(**loc_dict), in_place="never"
        )

    dm_dict = {
        "type": "DerivativeMolecule",
        "components": [
            {"type": "TraversalBlock", "component": adjacency_dict},
            terminus_dict,
        ],
    }
    dm = models.DerivativeMolecule(**dm_dict)
    assert ga4gh_identify(dm, recursive=True) == dm.id
    assert dm.id == ga4gh_identify(
        models.DerivativeMolecule(**dm_dict), in_place="never"
    )
    assert dm.components[0].component.model_dump(exclude_none=True) == (
        adjacency.model_dump(exclude_none=True)
    )
    terminus = dm.components[1]
    assert terminus.id == ga4gh_identify(
        models.Terminus(**terminus_dict), in_place="never"
    )
    assert terminus.location.id == ga4gh_identify(
        models.SequenceLocation(**terminus_dict["location"]), in_place="never"
    )
