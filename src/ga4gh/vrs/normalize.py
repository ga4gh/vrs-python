"""Normalize VRS objects.

Allele normalization validates bounds, trims shared sequence, expands repeat
ambiguity, and chooses a literal or reference-length expression. Substitutions
and identity alleles return before expansion.

For reference ``CAAAG``, inserting ``A`` inside the run expands as follows::

    input:    [2, 2), literal "A"
    expanded: [1, 4), reference "AAA", alternate "AAAA"
    output:   ReferenceLengthExpression(length=4, repeatSubunitLength=1)

A substitution needs only trimming: ``ACGT -> ATGT`` at [0, 4) becomes
``C -> T`` at [1, 2), with a LiteralSequenceExpression.

Given an inline literal Allele and a data proxy serving its reference::

    from ga4gh.vrs import normalize

    compact = normalize(allele, data_proxy, rle_seq_limit=0)
    with_sequence = normalize(allele, data_proxy, rle_seq_limit=None)

0 omits the optional RLE sequence; None retains it without a length limit.
A positive limit retains the complete sequence only if it fits. Use the original
literal input for each call: existing RLE states are returned unchanged.

VRS requires comparing both sides of a ``RelativeAllele`` junction after
normalizing the base allele. The object records offsets for only one side.
Supply both base positions from the alignment used to construct the allele.
The normalizer chooses which side to use.

For a splice junction, find the two exons flanking the transcript coordinate
``mappedSequenceLocation.anchor``. Use the genomic inter-residue boundaries
facing the intron, in transcript order. For example, suppose the aligned
exons span ``[100, 200)`` and ``[350, 450)`` on the genome.

* On the forward strand, the transcript leaves the first exon at 200 and enters
  the next at 350. Pass ``anchor_positions=(200, 350)``.
* On the reverse strand, the transcript leaves the higher-coordinate exon at 350
  and enters the next at 200. Pass ``anchor_positions=(350, 200)``.

For the reverse-strand example::

    result = normalize(relative_allele, data_proxy, anchor_positions=(350, 200))
    mapped = result.relativeLocation.mappedSequenceLocation

Normalization updates ``mapped.anchorOrientation``, ``mapped.offsetStart`` and
``mapped.offsetEnd`` while preserving the junction coordinate ``mapped.anchor``.

See https://github.com/ga4gh/vrs/blob/2.1.1/docs/source/conventions/normalization.rst
"""

import itertools
import logging
from collections.abc import Callable, Iterator
from enum import IntEnum
from typing import NamedTuple, TypeVar, cast

from bioutils.normalize import NormalizationMode
from bioutils.normalize import normalize as _normalize
from bioutils.sequences import reverse_complement
from pydantic.main import BaseModel

from ga4gh.core import ga4gh_digest, is_pydantic_instance, pydantic_copy
from ga4gh.vrs import models
from ga4gh.vrs.dataproxy import SequenceProxy, _DataProxy

_logger = logging.getLogger(__name__)

_Model = TypeVar("_Model", bound=BaseModel)

# bioutils accepts any number of alleles. We pass one reference and one alternate.
_BiallelicResult = tuple[tuple[int, int], tuple[str, str]]


class PosType(IntEnum):
    """Define the kind of position on a location"""

    INTEGER = 0
    RANGE_LT_OR_EQUAL = 1
    RANGE_GT_OR_EQUAL = 2


class LocationPos(NamedTuple):
    """Define Allele location pos value and type"""

    value: int
    pos_type: PosType


def _get_allele_location_pos(pos: int | models.Range | None) -> LocationPos | None:
    """Get the representative coordinate of an integer or indefinite range.

    :param pos: Start or end of the allele location.
    :return: The coordinate and its type, or None for a missing or definite range.
    """
    if isinstance(pos, int):
        return LocationPos(pos, PosType.INTEGER)
    if pos is None:
        return None

    lower, upper = pos.root
    if lower is None and upper is not None:
        return LocationPos(upper, PosType.RANGE_LT_OR_EQUAL)
    if upper is None and lower is not None:
        return LocationPos(lower, PosType.RANGE_GT_OR_EQUAL)

    return None


def _get_new_allele_location_pos(
    new_pos_val: int, pos_type: PosType
) -> int | models.Range:
    """Get updated location pos on normalized allele

    :param new_pos_val: New position after normalization
    :param pos_type: Original position type used in pre-normalized VRS Allele object
    :return: Updated position as integer or VRS Range object
    """
    if pos_type == PosType.INTEGER:
        val = new_pos_val
    elif pos_type == PosType.RANGE_LT_OR_EQUAL:
        val = models.Range([None, new_pos_val])
    else:
        val = models.Range([new_pos_val, None])
    return val


def _normalize_allele(
    input_allele: models.Allele, data_proxy: _DataProxy, rle_seq_limit: int | None = 50
) -> models.Allele:
    """Normalize an Allele using fully justified normalization.

    Adapted from NCBI's VOCA, this expands ambiguous representations over the entire
    region of ambiguity so they can be compared with other alleles.

    Normalization requires an inline SequenceLocation and SequenceReference.
    Return the input unchanged for unresolved references, missing coordinates,
    definite ranges, or nonliteral states.

    If attempting to re-normalize a ReferenceLengthExpression allele, use
    denormalize_reference_length_expression to construct a LiteralSequenceExpression
    allele and then call normalize() on that LiteralSequenceExpression allele.

    See:
    https://vrs.ga4gh.org/en/2.0/conventions/normalization.html#literalsequenceexpression-alleles

    :param input_allele: Input VRS Allele object
    :param data_proxy: SeqRepo dataproxy
    :param rle_seq_limit: If RLE is set as the new state, set the limit for the length
        of the `sequence`.
        To exclude `sequence` from the response, set to 0.
        For no limit, set to `None`.
    :return: Normalized allele, or the input if normalization is unsupported.
    :raises DataProxyValidationError: If the allele location is out of bounds on its
        sequence
    """
    if not isinstance(input_allele.state, models.LiteralSequenceExpression):
        _logger.warning(
            "`input_allele.state` was not a LiteralSequenceExpression, returning `input_allele` with no normalization."
        )
        return input_allele

    location = input_allele.location

    if not isinstance(location, models.SequenceLocation) or not isinstance(
        location.sequenceReference, models.SequenceReference
    ):
        _logger.warning(
            "`input_allele.location.sequenceReference` expects a `SequenceReference`, "
            "returning `input_allele` with no normalization."
        )
        return input_allele

    # 0: Get reference sequence and interval
    alias = f"ga4gh:{location.sequenceReference.refgetAccession}"
    ref_seq = SequenceProxy(data_proxy, alias)

    # Reject locations that do not exist on the sequence before anything is fetched,
    # since out-of-range fetches may be silently truncated by the sequence backend.
    # Done before the early returns below, which skip definite ranges.
    data_proxy.validate_location_bounds(alias, location.start, location.end)

    start = _get_allele_location_pos(location.start)
    end = _get_allele_location_pos(location.end)

    if start is None or end is None:
        return input_allele

    ival = (start.value, end.value)
    start_pos_type = start.pos_type
    end_pos_type = end.pos_type
    alt_seq = input_allele.state.sequence.root or ""
    alleles = (None, alt_seq)

    # 1: trim shared flanking sequence
    trim_ival, trim_alleles = _trim_for_normalization(
        ref_seq, ival, alleles, start, end
    )

    trim_ref_seq = ref_seq[trim_ival[0] : trim_ival[1]]
    trim_alt_seq = trim_alleles[1]
    len_trimmed_ref = len(trim_ref_seq)
    len_trimmed_alt = len(trim_alt_seq)
    seed_length = len_trimmed_ref or len_trimmed_alt
    identity_case = trim_ref_seq == trim_alt_seq

    new_allele: models.Allele = pydantic_copy(input_allele)

    # 2.a: Reference allele (ref==alt after trim): use original span and return RLE
    # length = repeatSubunitLength = seed_length (the input sequence length)
    if identity_case:
        _set_location_from_interval(new_allele, ival, start_pos_type, end_pos_type)
        return _define_rle_allele(
            new_allele, seed_length, seed_length, rle_seq_limit, alt_seq
        )

    # 2.b: Substitution: both sides non-empty and different after trim.
    if len_trimmed_ref and len_trimmed_alt:
        _set_location_from_interval(new_allele, trim_ival, start_pos_type, end_pos_type)
        state = cast(models.LiteralSequenceExpression, new_allele.state)
        state.sequence = models.sequenceString(trim_alt_seq)
        return new_allele

    # 3: Expand ambiguity by rolling left + right
    expanded = _normalize(
        ref_seq,
        trim_ival,
        (None, trim_alt_seq),
        mode=NormalizationMode.EXPAND,
        trim=not identity_case,  # bioutils will not trim identical alleles
    )
    new_ival, new_alleles = cast(_BiallelicResult, expanded)

    # 4: Get the extended sequences
    extended_ref_seq = ref_seq[new_ival[0] : new_ival[1]]
    extended_alt_seq = new_alleles[1]
    len_extended_alt = len(extended_alt_seq)
    len_extended_ref = len(extended_ref_seq)

    # 5.a
    if not extended_ref_seq:
        _set_location_from_interval(new_allele, new_ival, start_pos_type, end_pos_type)
        new_allele.state = models.LiteralSequenceExpression(
            sequence=models.sequenceString(extended_alt_seq)
        )
        return new_allele

    # 5.b
    if len_extended_alt < len_extended_ref:
        _set_location_from_interval(new_allele, new_ival, start_pos_type, end_pos_type)
        return _define_rle_allele(
            new_allele, len_extended_alt, seed_length, rle_seq_limit, extended_alt_seq
        )

    # 5.c
    if len_extended_alt > len_extended_ref:
        factors = _factor_gen(seed_length)
        for cycle_length in factors:
            if cycle_length > len_extended_ref:
                # factors are ascending, so all remaining factors are too long
                break
            cycle_start = len_extended_ref - cycle_length
            if _is_valid_cycle(cycle_start, extended_ref_seq, extended_alt_seq):
                _set_location_from_interval(
                    new_allele, new_ival, start_pos_type, end_pos_type
                )
                # 5.c.2 / 5.d: reference-derived ambiguous insertion
                return _define_rle_allele(
                    new_allele,
                    len_extended_alt,
                    cycle_length,
                    rle_seq_limit,
                    extended_alt_seq,
                )
        # 5.c.3
        _set_location_from_interval(new_allele, new_ival, start_pos_type, end_pos_type)
        new_allele.state = models.LiteralSequenceExpression(
            sequence=models.sequenceString(extended_alt_seq)
        )
        return new_allele

    # 5.e: Otherwise return literal Allele using expanded interval/state (spec step 5 final bullet)
    _set_location_from_interval(new_allele, new_ival, start_pos_type, end_pos_type)
    new_allele.state = models.LiteralSequenceExpression(
        sequence=models.sequenceString(extended_alt_seq)
    )
    return new_allele


def _trim_for_normalization(
    ref_seq: SequenceProxy,
    ival: tuple[int, int],
    alleles: tuple[None, str],
    start: LocationPos,
    end: LocationPos,
) -> tuple[tuple[int, int], tuple[str | None, str]]:
    """Trim common prefix and suffix from the intervals.

    Return the trimmed interval and trimmed alleles:
        ((trim_start, trim_end), (trim_ref, trim_alt))

    If the alleles are the same, return the original interval and alleles. The first
    allele (ref) will be populated by bioutils.

    :param ref_seq: Reference sequence proxy.
    :param ival: Input start and end coordinates.
    :param alleles: Reference placeholder and alternate sequence.
    :param start: Representative start position.
    :param end: Representative end position.
    :return: Trimmed interval and allele sequences.
    :raises ValueError: If trimming fails for a non-reference allele.
    """
    try:
        trimmed = _normalize(ref_seq, ival, alleles, mode=None, trim=True)
    except ValueError as e:
        ref_at_location = ref_seq[start.value : end.value]
        alt_seq = alleles[1]
        if ref_at_location == alt_seq:
            # return (ival, (None, ref_at_location))
            return ival, alleles
        msg = (
            "Unexpected bioutils trim error for non reference allele: "
            f"ref='{ref_at_location}', alt='{alt_seq}'"
        )
        raise ValueError(msg) from e

    return cast(_BiallelicResult, trimmed)


def _set_location_from_interval(
    allele: models.Allele,
    ival: tuple[int, int],
    start_pos_type: PosType,
    end_pos_type: PosType,
) -> None:
    """Update ``allele`` start and end location

    :param allele: Allele to modify in place.
    :param ival: Start and end coordinates.
    :param start_pos_type: Representation of the original start position.
    :param end_pos_type: Representation of the original end position.
    """
    # _normalize_allele checks for an inline location before copying the allele.
    location = cast(models.SequenceLocation, allele.location)
    location.start = _get_new_allele_location_pos(ival[0], start_pos_type)
    location.end = _get_new_allele_location_pos(ival[1], end_pos_type)


def denormalize_reference_length_expression(
    ref_seq: str,
    repeat_subunit_length: int,
    alt_length: int,
) -> str:
    """Expand a ReferenceLengthExpression into its alternate sequence.

    Repeat the reference subunit to alt_length characters, including a trailing partial
    copy when needed.

    e.g. "ACGT" (repeat_subunit_length=4, length=10) -> "ACGTACGTAC" (ACGT ACGT AC)

    :param ref_seq: The reference sequence to be denormalized.
    :param repeat_subunit_length: The length of the repeat subunit.
    :param alt_length: The length of the alternate sequence that was compacted during normalization.

    :return: Expanded alternate sequence.
    :raises ValueError: If the subunit length is negative or exceeds the reference length.
    :raises ZeroDivisionError: If the repeat subunit length is zero.
    """
    repeat_subunit = ref_seq[:repeat_subunit_length]
    if len(repeat_subunit) != repeat_subunit_length:
        raise ValueError(  # noqa: TRY003
            f"Repeat subunit length {repeat_subunit_length} is not equal to the length of the repeat subunit {len(repeat_subunit)}"  # noqa: EM102
        )
    repeat_count = alt_length // repeat_subunit_length
    remainder = alt_length % repeat_subunit_length
    alt = repeat_subunit * repeat_count
    alt += repeat_subunit[:remainder]
    return alt


def _factor_gen(n: int) -> Iterator[int]:
    """Yield all factors of an integer in ascending order.

    The first factor that passes `_is_valid_cycle` becomes the ``repeatSubunitLength``,
    so ascending order selects the smallest valid factor (VRS 2.1 normalization). VRS
    2.0 selected the largest; see ``PrevVrsVersion.V2_0`` for computing 2.0 digests.

    :param n: Positive integer to factor. Nonpositive inputs yield no values.
    :return: Iterator yielding factors from smallest to largest.
    """
    upper_factors = []
    i = 1
    while i * i <= n:
        if n % i == 0:
            yield i
            if n // i != i:
                upper_factors.append(n // i)
        i += 1
    yield from reversed(upper_factors)


def _define_rle_allele(
    allele: models.Allele,
    length: int,
    repeat_subunit_length: int,
    rle_seq_limit: int | None,
    extended_alt_seq: str,
) -> models.Allele:
    """Replace an allele state with a reference length expression.

    :param allele: Allele to modify in place.
    :param length: Alternate sequence length.
    :param repeat_subunit_length: Length of the repeating unit.
    :param rle_seq_limit: Maximum sequence length to retain, or None for no limit.
    :param extended_alt_seq: Expanded alternate sequence.
    :return: Updated allele.
    """
    allele.state = models.ReferenceLengthExpression(
        length=length, repeatSubunitLength=repeat_subunit_length
    )

    if (rle_seq_limit and length <= rle_seq_limit) or (rle_seq_limit is None):
        allele.state.sequence = models.sequenceString(extended_alt_seq)

    return allele


def _is_valid_cycle(template_start: int, template: str, target: str) -> bool:
    """Check whether the target suffix repeats the template cycle.

    :param template_start: Start of a nonempty repeating unit within the template.
    :param template: Reference sequence containing the repeating unit.
    :param target: Alternate sequence whose suffix is checked.
    :return: Whether all suffix characters match the cycle. The template-length
        prefix is not compared; an empty suffix matches.
    :raises StopIteration: If the cycle is empty and the target suffix is not.
    """
    cycle = itertools.cycle(template[template_start:])
    for char in target[len(template) :]:  # noqa: SIM110
        if char != next(cycle):
            return False
    return True


def _relative_offsets(
    start: int, end: int, anchor: int, *, reverse: bool
) -> tuple[int, int]:
    """Project a base interval onto one side of the junction.

    :param start: Inter-residue start on the base sequence.
    :param end: Inter-residue end on the base sequence.
    :param anchor: Base position of the selected side.
    :param reverse: Whether the alignment reverses sequence order.
    :return: Offsets in mapped sequence order.
    """
    if reverse:
        # The base interval's end maps to the start on the reverse strand.
        return anchor - end, anchor - start

    return start - anchor, end - anchor


def _validate_relative_alignment(
    base: models.SequenceLocation,
    mapped: models.SequenceOffsetLocation,
    anchor_positions: tuple[int, int],
) -> bool:
    """Check the input offsets before trimming or expansion changes the interval.

    :param base: Original base interval.
    :param mapped: Original anchor orientation and offsets.
    :param anchor_positions: Base positions in mapped left-to-right order.
    :return: False if imprecise coordinates prevent normalization.
    :raises ValueError: If the anchors are invalid or contradict the input offsets.
    """
    if not (
        isinstance(base.start, int)
        and isinstance(base.end, int)
        and isinstance(mapped.offsetStart, int)
        and isinstance(mapped.offsetEnd, int)
    ):
        _logger.warning("RelativeAllele normalization requires precise coordinates.")
        return False

    if (
        not isinstance(anchor_positions, tuple)
        or len(anchor_positions) != 2
        or any(type(pos) is not int or pos < 0 for pos in anchor_positions)
        or anchor_positions[0] == anchor_positions[1]
    ):
        msg = "anchor_positions must contain two distinct nonnegative integers"
        raise ValueError(msg)

    left, right = anchor_positions
    anchor = (
        left if mapped.anchorOrientation == models.AnchorOrientation.LEFT else right
    )
    expected = _relative_offsets(base.start, base.end, anchor, reverse=left > right)

    if expected != (mapped.offsetStart, mapped.offsetEnd):
        msg = "anchor_positions disagree with the mapped offsets"
        raise ValueError(msg)

    return True


def _select_relative_anchor(
    start: int, end: int, anchor_positions: tuple[int, int]
) -> tuple[models.AnchorOrientation, tuple[int, int]]:
    """Choose the closer anchor for the normalized base interval.

    :param start: Normalized base start.
    :param end: Normalized base end.
    :param anchor_positions: Base positions in mapped left-to-right order.
    :return: Selected orientation and inter-residue offsets.
    """
    left, right = anchor_positions
    reverse = left > right

    # Assess both mappings, "each adjusted to match the normalized base coordinates".
    left_offsets = _relative_offsets(start, end, left, reverse=reverse)
    right_offsets = _relative_offsets(start, end, right, reverse=reverse)

    # 1) Select the anchor with the smaller maximum magnitude among the
    #    `start` and `end` coordinates.
    left_magnitude = max(map(abs, left_offsets))
    right_magnitude = max(map(abs, right_offsets))

    # 2) In the event the maximum magnitudes are equal, use the left anchor.
    if left_magnitude <= right_magnitude:
        return models.AnchorOrientation.LEFT, left_offsets

    return models.AnchorOrientation.RIGHT, right_offsets


def _relative_state(
    normalized: models.LiteralSequenceExpression | models.ReferenceLengthExpression,
    original: models.LiteralSequenceExpression,
    *,
    reverse: bool = False,
) -> models.LiteralSequenceExpression | models.ReferenceLengthExpression:
    """Preserve each state's annotations when applying the normalized sequence.

    :param normalized: State returned by base allele normalization.
    :param original: Original base or mapped state from the copied allele.
    :param reverse: Reverse-complement the sequence if present.
    :return: A state in the requested orientation without a stale identifier.
    """
    state = normalized.model_copy(deep=True)
    state.id = None
    state.name = original.name
    state.description = original.description
    state.aliases = original.aliases
    state.extensions = original.extensions

    # An RLE may omit the sequence when it exceeds rle_seq_limit.
    if reverse and state.sequence is not None:
        state.sequence = models.sequenceString.model_validate(
            reverse_complement(state.sequence.root)
        )

    return state


def _normalize_relative_allele(
    allele: models.RelativeAllele,
    data_proxy: _DataProxy,
    *,
    anchor_positions: tuple[int, int] | None = None,
    rle_seq_limit: int | None = 50,
) -> models.RelativeAllele:
    """Normalize the base allele and choose the closest mapped anchor.

    :param allele: Relative allele with inline locations and literal states.
    :param data_proxy: Proxy for the base reference sequence.
    :param anchor_positions: Base inter-residue positions in mapped left-to-right order.
    :param rle_seq_limit: Maximum retained RLE sequence length, or None for no limit.
    :return: A normalized copy or the original for unsupported inputs.
    :raises ValueError: If the anchors are invalid or contradict the input offsets.
    :raises DataProxyValidationError: If the base interval is out of bounds.
    """
    if anchor_positions is None:
        _logger.warning("RelativeAllele normalization requires anchor_positions.")
        return allele

    result = allele.model_copy(deep=True)
    location = result.relativeLocation

    if not (
        isinstance(location, models.RelativeSequenceLocation)
        and isinstance(location.baseSequenceLocation, models.SequenceLocation)
        and isinstance(location.mappedSequenceLocation, models.SequenceOffsetLocation)
        and isinstance(result.baseState, models.LiteralSequenceExpression)
        and isinstance(result.mappedState, models.LiteralSequenceExpression)
    ):
        _logger.warning("RelativeAllele requires inline locations and literal states.")
        return allele

    base = location.baseSequenceLocation
    mapped = location.mappedSequenceLocation

    if not _validate_relative_alignment(base, mapped, anchor_positions):
        return allele

    # Normalize the `base state` and `base sequence location` as a regular Allele.
    base_allele = models.Allele(location=base, state=result.baseState)
    normalized = _normalize_allele(base_allele, data_proxy, rle_seq_limit)
    interval = normalized.location

    if (
        normalized is base_allele
        or not isinstance(interval, models.SequenceLocation)
        or not isinstance(interval.start, int)
        or not isinstance(interval.end, int)
        or isinstance(normalized.state, models.LengthExpression)
    ):
        return allele

    orientation, offsets = _select_relative_anchor(
        interval.start, interval.end, anchor_positions
    )
    mapped.anchorOrientation = orientation
    mapped.offsetStart, mapped.offsetEnd = offsets

    # An embedded reference sequence describes only the original interval.
    if (interval.start, interval.end) != (base.start, base.end):
        interval.sequence = None

    location.baseSequenceLocation = interval

    left, right = anchor_positions
    result.baseState = _relative_state(normalized.state, result.baseState)
    result.mappedState = _relative_state(
        normalized.state, result.mappedState, reverse=left > right
    )

    # The new coordinates can change identifiers at every enclosing level.
    mapped.id = None
    for obj in (result, location, interval):
        obj.id = obj.digest = None

    return result


# TODO _normalize_genotype?


def _normalize_cis_phased_block(
    o: models.CisPhasedBlock,
    data_proxy: _DataProxy | None = None,  # noqa: ARG001
) -> models.CisPhasedBlock:
    """Sort block members by their GA4GH digests in place.

    :param o: Block to normalize.
    :param data_proxy: Unused sequence data proxy.
    :return: Updated block.
    """
    # Inline Allele members are identifiable, so each has a string digest.
    o.members = sorted(o.members, key=lambda member: cast(str, ga4gh_digest(member)))
    return o


handlers: dict[str, Callable[..., BaseModel]] = {
    "Allele": _normalize_allele,
    "RelativeAllele": _normalize_relative_allele,
    "CisPhasedBlock": _normalize_cis_phased_block,
}


def normalize(
    vo: _Model,
    data_proxy: _DataProxy | None = None,
    **kwargs: int | tuple[int, int] | None,
) -> _Model:
    """Normalize a VRS object by type.

    For a ``RelativeAllele``, provide inline locations, integer coordinates and
    offsets, and literal states on both sequences.

    VRS specifies how to select the anchor and leaves the alignment source
    to the implementation. For a splice junction, pass the genomic boundaries
    on either side of the intron in transcript order. Keep them in descending
    order on the reverse strand. If ``anchor_positions`` is omitted, this
    function logs a warning and returns the input unchanged.

    :param vo: VRS object to normalize.
    :param data_proxy: Sequence proxy for Allele and RelativeAllele.
    :param kwargs: For RelativeAllele, pass ``anchor_positions=(left, right)``
        as distinct nonnegative base positions in mapped sequence order.
        For both allele types, ``rle_seq_limit`` defaults to 50 residues.
        Use 0 to omit RLE sequences or None to retain any length.
    :return: A normalized copy for supported alleles. CisPhasedBlock members
        are sorted in place. Unsupported inputs are returned unchanged.
    :raises TypeError: If the input is not a Pydantic model.
    :raises AttributeError: If the model has no VRS type.
    :raises ValueError: If anchor positions are invalid or inconsistent.
    :raises DataProxyValidationError: If the base interval is out of bounds.
    """
    if not is_pydantic_instance(vo):
        msg = f"Object is of class {vo.__class__} (with parents {vo.__class__.__mro__}), but normalize requires objects that inherit from pydantic.BaseModel."
        raise TypeError(msg)

    # VRS entities expose a type discriminator that BaseModel does not declare.
    vo_type = cast(models.Entity, vo).type
    handler = handlers.get(vo_type)
    if handler is None:
        return vo

    # Every handler preserves the concrete model type of its input.
    return cast(_Model, handler(vo, data_proxy, **kwargs))
