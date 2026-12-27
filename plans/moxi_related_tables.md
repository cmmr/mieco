# moxi: related tables and field roles (draft for the owner)

2026-12-27. A proposal for `cmmr/moxi`'s specification. Nothing here is in
moxi yet. It needs **no change of the binary format**: everything is tables
that the format can already hold, plus registered keys and preferred names
(section 15 of the specification). To be confirmed while writing the
reference implementation's checks: that an axis which no matrix uses is
accepted by every reader.

## The need

Samples are taken from subjects at times. What is known about a subject
does not come one row per sample:

- static facts (country of birth);
- static lists (countries visited in the last year);
- readings that change slowly (weight, height), at their own times;
- events (medications, treatments, symptoms), at their own times, many or
  none per subject;
- and a subject with **no** antibiotics must differ from one whose
  antibiotics are **not known**.

## What the format already has

| Need | In moxi today |
|:--|:--|
| a table that is not of samples or features | an axis of role 3 ("other") with its fields |
| a key from one table to another | logical type `ref`: entry numbers of a named axis, checked by readers |
| a list in a cell | physical type `list` (of enums, refs, numbers, strings) |
| an empty list against an unknown one | a missing list is not an empty list (7.3), and may have a reason (9.4) |
| times | `date`, `datetime`, the field attribute `tz` |

## Tables

One axis per kind of thing; one row per thing.

| Axis | One row per | Fields (examples) |
|:--|:--|:--|
| `sample` | sample | `subject` (ref to `subject`), `collection_date`, ... |
| `subject` | individual or site | `country_of_birth`, `countries_visited` (list), `sex`, ... |
| `medication` | administration | `subject` (ref), `drug` (ref to `drug`), `start`, `end`, `dose`, `unit`, `route` |
| `drug` | substance | `name`, `class`, `atc_code` |
| `measurement` | reading | `subject` (ref), `time`, `variable` (enum), `value`, `unit` |
| `symptom`, `treatment`, ... | event | `subject` (ref), `start`, `end`, ... |

- A sample's medications are a join on subject and time, made when asked
  for. Nothing sample-by-event is stored.
- An event that belongs to one sample (a biopsy's pathology) has a field
  that is a ref to `sample`.
- Entries of an event axis need identifiers, as every axis does; a writer
  may number them (`medication:1`, ...).

### New registered axis attribute: `entity`

| Value | The axis holds |
|:--|:--|
| `subject` | the individuals or sites that samples are taken from |
| `event` | things that happen to a subject, with a time or a period |
| `measurement` | readings of a subject, one variable and one value each |
| `vocabulary` | the things that other tables name (drugs, diagnoses) |

So that a tool finds these tables without guessing from names. Absent: an
axis of results or of anything else, as now.

## None, or not known: `coverage`

No rows for a subject in `medication` says nothing by itself. A table of
events therefore says what it covers, per subject, with fields **on the
subject axis** that carry the new field attribute `covers` (the name of
the event axis):

| Field on `subject` | Type | Meaning |
|:--|:--|:--|
| `medication_from` | datetime or date, `covers = "medication"`, `bound = "from"` | records are complete from this time |
| `medication_until` | the same, `bound = "until"` | ... until this time |

- Within the window, no rows means **none**. Outside it, **not known**.
- A missing bound has a reason (`not_collected`, `restricted_access`, ...).
  Both missing: nothing is known for that subject.
- A table that is complete for everyone for the whole study may say so
  once, as an axis attribute `complete = true` on the event axis.
- Simpler studies may use one bool field `medication_recorded` with
  `covers = "medication"` and no `bound`: true, complete for the study's
  period; false or missing, not known.

## Roles: which field is the subject, the time, ...

Functions for longitudinal, paired or batch designs need to know which
field is which. Today the user names it in every call. **New registered
axis attributes**, each the name of a field of that axis:

| Key | The field that holds | Used for |
|:--|:--|:--|
| `subject_key` | the individual or site (a ref to a subject axis, or an identifier) | paired and repeated measures, random effects, volatility |
| `time_key` | when: a datetime, a date, a number (day, age, time point) or an ordered enum | longitudinal methods, trajectories, first differences |
| `time_end_key` | on event axes: when the event ended | joining events to samples |
| `sample_key` | on other axes: the sample an entry belongs to (a ref to the sample axis) | events tied to one sample |
| `group_key` | the study's main grouping (treatment, condition) | the default of `groups`, `x`, a formula's first term |
| `batch_key` | the batch or run | batch correction, batch as a covariate |
| `role_key` | what kind of sample: `sample_role` (15.3) | finding controls and blanks (decontamination, filtering) |
| `location_key` | where: one field, or two (latitude, longitude) | spatial methods, distance decay |

- On the sample axis these are the file's "global" roles. An event axis has
  its own `subject_key` and `time_key`, since its subject and time fields
  are its own.
- MIxS names are preferred for the fields themselves (`host_subject_id`,
  `collection_date`) and **not required**: the key says which field plays
  the role, whatever it is called.
- A key MUST name a field of its axis (`location_key`: one or two). A file
  in which it does not is invalid, as for `default`.
- `time_key` for a relative time (days since enrolment) is a number with
  the field attribute `unit`; that is also the way to keep real dates out
  of a file.

*The owner's name for `time_key` was `longitudinal_key`; `time_key` is
shorter and also fits event tables. Either is one line to change.*

### How a program uses them (mieco)

- An argument the user gives always wins.
- An argument left out, where a function needs that role, is taken from
  the key; the call's record and the result's history say which field was
  used, as if the user had named it.
- No key and no argument: the error of today, with a line that names the
  key that would have answered it.
- Writing: `write_moxi(..., roles = list(subject = "patient", time = "day"))`,
  and a function to set them on an existing dataset.

## Why not structs

A list of records in a subject's cell (Arrow's struct, map, union) holds
the same facts, but every reader must then decode nested types, the result
is not a data frame in R or pandas, and an event that belongs to a subject
*and* a sample has no one parent. Tables with refs are what the format
already does, and what a relational database would hold.

## Readers' help (small, optional)

- R and Python: a related table as a data frame, with refs shown as the
  identifiers they point to; `coverage` as columns.
- One function that joins events to samples by subject and a window of
  time ("antibiotics in the 30 days before"), giving none, some or not
  known. That is where mieco would begin to use any of this.

## What would be written

1. Specification: section 15.2 (`entity`, the role keys, `complete`), 15.3
   (`covers`, `bound`), a new section "Related tables" with the example
   above, validation rules (18), a test file (19).
2. Reference implementation: the checks; setting and reading the keys;
   nothing else.
3. R and Python packages of moxi: the readers' help.
4. mieco: roles as defaults of arguments; later, the join.
