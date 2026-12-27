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

## Roles (the owner's decisions, 2026-12-27)

Functions for longitudinal, paired or batch designs need to know which
field is which. Today the user names it in every call. Three things say
it once, in the file.

### Structural keys

Registered attributes, each the **name of a field**:

| Key | Names the field that holds |
|:--|:--|
| `subject_key` | who or what a row belongs to: the individual or site |
| `time_key` | when: a datetime, a date, a number (day, age, time point) or an ordered enum |
| `time_end_key` | on event tables: when the event ended |
| `sample_key` | on tables other than of samples: the sample a row belongs to |

- **Set at the file's level or an axis's; the axis's wins.** A file-level
  key applies to every axis that has a field of that name, so a study
  sets `subject_key = "subject"` and `time_key = "date"` once and uses
  those field names in its sample, medication and measurement tables
  alike. Writers SHOULD set keys at the file's level and reuse a field's
  name wherever it holds the same property; an axis attribute is for the
  table that must differ.
- An axis-level key MUST name a field of that axis. A file-level key MUST
  name a field of at least one axis. A file in which one does not is
  invalid, as for `default`.
- MIxS names are preferred for the fields (`host_subject_id`,
  `collection_date`) and **not required**: the key says which field plays
  the part, whatever it is called.
- A relative time (days since enrolment) is a number with the field
  attribute `unit`; that is also how real dates are kept out of a file.

*`time_key` is the owner's choice, over `longitudinal_key`. No
`control_key`: the field is found by its name, below.*

### Controls: the field `control_type`

The preferred field `sample_role` (15.3) becomes **`control_type`**. A
missing value means the sample is not a control.

| Value | |
|:--|:--|
| `negative` | a negative control, of no named kind |
| `blank` | negative: a reagent or extraction blank |
| `positive` | a positive control, of no named kind |
| `mock_community` | positive: of known composition |
| `pooled_qc` | neither: a pooled reference for a run's quality |

Each registered value is negative, positive or neither, so a program finds
the negatives without being told. Other values are allowed. A missing
value's reason may say more (`not_applicable`: not a control;
`not_collected`: not known whether it is one); without a reason it is not
a control.

### Field roles: the field attribute `role`

One or more tags on a field (a string, or a sequence of them). Tags that
are not in this list are allowed.

| Tag | The field is | Example |
|:--|:--|:--|
| `exposure` | a variable of interest: assigned, or what the study contrasts | treatment arm, diet |
| `outcome` | a result measured on the sample or subject | disease score, weight change |
| `covariate` | observed and recorded, not part of the design | rainfall, age, BMI |
| `confounder` | to be adjusted for | antibiotic use, sex |
| `block` | a grouping within whose levels samples are not independent | subject, cage, plot, family |
| `batch` | a technical grouping from processing | extraction batch, sequencing run |
| `load` | total microbial load or DNA concentration | qPCR copies, ng/uL |
| `location` | spatial coordinates | latitude, longitude |
| `technical` | a measurement of the process, not the biology | read depth, RNA integrity |
| `identifier` | a label that is never a variable of an analysis | barcode, accession |

A field may have several: a subject is often `block` and `exposure`.

**The reference level of a factor is its first level** (the first level of
an enum), always. There is no attribute for it.

What mieco's arguments ask for, from its schema (functions that have the
argument): `groups` 59, `split` 36, `formula` 23, a reference level
(`contrast`, `control`, `ref_batch`) 14, `subjects` 8, time (`states`,
`time`, `x`) 8, blocks (`strata`, `plots`) 8, `given` 7, an outcome (`y`)
6, `batch` 4, negative controls (`neg`) 3, `folds` 3, load (`conc`,
`load`) 5, `space` 1. `split` and `folds` are choices of an analysis, not
properties of the data, and have no tag.

### How a program uses them (mieco)

- An argument the user gives always wins.
- An argument left out that needs **one field** is taken from the key, or
  from the tag when exactly one field has it (`subjects`, `batch`,
  `strata`, the negatives from `control_type`); the call's record and the
  result's history say which field was used, as if the user had named it.
- **A `formula` is never built from tags without the user seeing it.**
  Tags are what a form offers first (atima) and what an error names.
- No key, no tag and no argument: the error of today, with a line that
  names what would have answered it.
- Writing: `write_moxi(..., keys = list(subject = "patient", time = "day"),
  roles = list(diet = "exposure", cage = "block"))`, and functions to set
  them on an existing dataset.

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

1. Specification: 15.1 and 15.2 (the keys, `entity`, `complete`), 15.3
   (`role`, `control_type` for `sample_role`, `covers`, `bound`), a new section "Related tables" with the example
   above, validation rules (18), a test file (19).
2. Reference implementation: the checks; setting and reading the keys;
   nothing else.
3. R and Python packages of moxi: the readers' help.
4. mieco: roles as defaults of arguments; later, the join.
