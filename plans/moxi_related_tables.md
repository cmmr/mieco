# moxi: related tables and field roles (now in moxi's specification)

> **2027-01-01 (the owner):** the structural keys (`subject_key`, `time_key`, `batch_key`) and mieco's key defaults are withdrawn, from moxi 0.8.0 and from mieco the same day: more trouble than they are worth. Arguments such as `subject`, `time`, `batch` and `neg` are always given by the caller. What is said of keys below is of before. The sample axis is called `samples`.

> **2026-12-30, later (the owner):** the event axis, `time_end_key` and `sample_key` are cut from moxi 0.3 and deferred until a tool reads one. 0.3 keeps roles sample, feature, subject and other, and the keys `subject_key` and `time_key`; and `batch_key` was added, and an axis can say that it has no such key.

> **2026-12-31 (the owner):** no roles at all. An axis has one flag, for features; axis 0 is the sample axis by its position; the subjects and the batches can be on any axis; what is above and below a sample is told by refs, without recommended names. moxi's library 0.7.0, format still 0.3, and in mieco the same day. What is said of roles below is of before.

**2026-12-30: written into `cmmr/moxi`** (`03cef15`) as version 0.3 of the
format: now `spec/development.md` (D8.1, D15.2, D15.3, D19) and `spec/standard-usage.md` (U2, U3, U7),
`docs/design.md` sections 2.1 to 2.4, 12.1 and 12.2, and what is to be implemented in `plans/format-0.3.md` and
`plans/add-to-file.md` there. Those are the record now; the draft below is
kept for its reasoning and differs from them where the owner decided
otherwise on 2026-12-30:

- several axes of role `subject` are allowed;
- the field that `subject_key` names is always a ref to a subject axis;
- an event axis must have a subject or sample field named by a key;
- the version is 0.3, and a reader of 0.3 refuses files of 0.2;
- of the preferred field names (U3.2), `subject` and `time_point` are removed; MIxS's
  `collection_date` and `host_subject_id` stay;
- **coverage (`covers`, `bound`, `complete`) is left out for now;**
- one call that adds a matrix or table to an existing file is planned.

Implemented in moxi (its library 0.6.0) and, 2026-12-30, in mieco:
[core_moxi.md](core_moxi.md), section 5.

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
| an empty list against an unknown one | a missing list is not an empty list (F7.3), and may have a reason (F9.4) |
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

### More roles for an axis (the owner, 2026-12-27)

An axis's `role` (F8.1: one byte) is `sample`, `feature` or `other` today.
It gains two values, `other` moves to the end, and there is **no `entity`
attribute**:

| Code | Role | The axis holds |
|--:|:--|:--|
| 1 | `sample` | the samples (as now: exactly one, the first axis) |
| 2 | `feature` | measured features (as now) |
| 3 | `subject` | the individuals or sites that samples are taken from |
| 4 | `event` | what is recorded of a subject at a time or over a period: medications, treatments, symptoms, readings such as weight |
| 255 | `other` | anything else: components, tests, terms, the things other tables name (drugs, diagnoses) |

- A writer sets the role when the table is added, as it does for samples
  and features; a user fills in nothing more.
- Readings (weight, height) are events; a table of drugs or diagnoses that
  others point to is `other`. (`measurement` and `vocabulary` were
  drafted as roles of their own and dropped.)
- 255 is the largest value of the byte; the specification reserves none
  of a role's values today (to be confirmed in F8.1 when it is written).
- **This is the one change of the binary format here.** The codes are
  contiguous, so 3 was `other` and is `subject`. moxi is in development
  (the owner): **a reader does not look at a file's version to read the
  role.** When the change is made, every example and test file of moxi
  and of mieco that can be found is written again, and that is all. A
  file of before that has an axis of role `other` reads it as `subject`
  until it is rewritten.
- Open: whether more than one axis may have the role `subject` (people
  and sites in one file); the draft allows it, and `subject_key` says
  which a table means.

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
- **The specification names no fields for the sample, the subject or
  the time** (the owner, 2026-12-27): a key says which field plays the
  part, whatever it is called. What MIxS and others call them
  (`samp_name`, `host_subject_id`, `collection_date`, `timepoint`) is for
  moxi's documentation later, not for the specification.
- A relative time (days since enrolment) is a number with the field
  attribute `unit`; that is also how real dates are kept out of a file.

*`time_key` is the owner's choice, over `longitudinal_key`. No
`control_key`: the field is `samp_category`, below.*

### Controls: MIxS's `samp_category` (the owner, 2026-12-27)

The preferred field `sample_role` (now U3.3) is **replaced by MIxS's
`samp_category`** (MIXS:0001383, "sample category", MIxS 7.0.1), used as
MIxS defines it:

| Value | MIxS's definition |
|:--|:--|
| `sample` | biological or environmental sample, including biological and technical replicates |
| `negative control` | used to detect contamination: field, extraction or PCR negatives (no-template control) |
| `positive control` | used to verify successful amplification or detection: extraction or PCR positives |
| `PCR standard` | known quantities of target nucleic acid, for calibration curves |
| `Other` | other types of samples |

- What a control is made of is MIxS's too, as two more preferred names:
  `neg_cont_type` (MIXS:0001321: DNA-free PCR mix, distilled water, empty
  collection device, empty collection tube, phosphate buffer, sterile
  swab, sterile syringe) and `pos_cont_type` (MIXS:0001322, text: a mock
  community, a single strain).
- moxi's former values map so: `blank` is `negative control` with a
  `neg_cont_type`; `mock_community` is `positive control` with a
  `pos_cont_type`; `pooled_qc` (metabolomics, proteomics) has no value in
  MIxS and is `Other`.
- A program finds the negatives as `samp_category == "negative control"`.
- EMPO's `empo_1` to `empo_3` (Qiita) class controls too (`Control`,
  `Negative`/`Positive`): a file may carry them as fields like any other.

### No tags for a field's part in an analysis (the owner, 2026-12-27)

A field attribute `role` (study factor, outcome, covariate, block, batch,
load, location, ...) was drafted and **dropped**: the keys above are
already much to ask of most users, and nothing would read the tags yet. A
file may still carry any attribute, of any name (D13); a list is registered
when something uses it. Established vocabulary to draw on then:
"study factor" (ISA-Tab, the Experimental Factor Ontology; OBI_0000750), a
blocking variable (STATO), exposure, outcome and confounder (epidemiology).

**The reference level of a factor is its first level** (the first level of
an enum), always. There is no attribute for it.

### How a program uses them (mieco)

- An argument the user gives always wins.
- An argument left out that needs the subject, the time or the controls
  is taken from the key (the negatives from `samp_category`); the call's
  record and the result's history say which field was used, as if the
  user had named it.
- No key and no argument: the error of today, with a line that names the
  key that would have answered it.
- Writing: `write_moxi(..., keys = list(subject = "patient", time = "day"))`,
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

1. Specification: F8.1 (the roles) and D19 (the version), D15.3 and U2
   (the keys, `complete`), U3
   (`covers`, `bound`), a new section "Related tables" (now U7.2) with the
   example above, validation rules (D18), a test file (D20).
2. Reference implementation: the checks; setting and reading the keys;
   nothing else.
3. R and Python packages of moxi: the readers' help.
4. mieco: roles as defaults of arguments; later, the join.
