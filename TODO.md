# TODO

## The WebGL2 fallback cannot hold a full-depth MSA

**Status:** open. The page refuses the fold with an explanation rather than
folding something weaker without saying so.

### What happens

In a browser with no WebGPU, the page falls back to LocalFold's WebGL2 driver,
and a fold of a 9mer against a class I allele dies with:

```
linear: 198713344 floats is past this context's 134217728
(2048 x MAX_TEXTURE_SIZE 16384 x 4); a 128-channel pair track reaches 1024 tokens here
```

### Why

The WebGL2 driver keeps every tensor in a texture, so one tensor cannot exceed
**2048 x MAX_TEXTURE_SIZE x 4** floats — **134,217,728** on a context whose
`MAX_TEXTURE_SIZE` is the usual 16384.

The tensor that overflows is the **MSA transition's 4x-wide up projection**,
which is `clusters x tokens x 256 x 4` floats. At this project's settings:

```
508 clusters x 382 tokens x (256 channels x 4)  =  198,713,344 floats   (1.48x the capacity)
```

508 is `maxMsaSequences` in `src/fold.js`; 382 is the spliced complex,
274 + 99 + 9. The arithmetic reproduces the reported number exactly, which is
what says the diagnosis is right.

**The hint in the message is a red herring.** "A 128-channel pair track reaches
1024 tokens here" is generic advice from the allocator: the pair track at 382
tokens is 382² x 128 = 18.7M floats and fits with room to spare. It is the MSA
**depth** that does not fit, not the length of the complex. Nothing about this
is specific to 9mers, and a longer peptide would not change it.

`webgl2MaxMsaSequences(tokens)` in `src/fold.js` is this arithmetic, with unit
tests in `test/fold.test.js`. At 382 tokens it returns **342**.

### The two ways out

1. **Fold with WebGPU.** Chrome or Edge 113+, or Safari 18+. All 508 clusters
   are kept, the fold is comparable with the upstream pipeline, and it is far
   faster. Nothing in the code needs to change. **This is the fix.**

2. **Fold at reduced depth on WebGL2.** Anything at or below `342` clusters at
   382 tokens fits. `?clusters=N` on the page URL does this today, e.g.
   `http://127.0.0.1:4174/?clusters=320`.

### Why 2 is not the default

A reduced-depth fold is **a different prediction, not a slower route to the same
one**. The tuned alignment is the whole of HISTOFold's method, so cutting the
clusters cuts the thing being evaluated, and 508 was chosen precisely because it
matches what the upstream pipeline uses (`AF2_MULTIMER_DEFAULTS` says why it is
508 and not 512). Clamping silently would hand back a number that looks like the
others and is not comparable with them.

So the page **refuses and explains**, naming the depth that would fit. The
refusal is the honest answer until the question below is measured.

### The open question

**How far can the depth fall before the prediction stops being comparable?**

That is a measurement, not a judgement, and it has not been made. What it needs:

- A set of complexes with known structures — the benchmark targets, so the
  comparison is against ground truth and not only against the 508-cluster fold.
- The same complexes folded at 508 and at each candidate depth
  (342 is the ceiling on WebGL2; 256, 192, 128 are the obvious steps below it).
- Peptide RMSD and the confidence numbers at each depth, against the crystal
  **and** against the 508-cluster fold — the second is what says whether a
  reduced-depth fold can stand in for a full one.
- The alignment is 2,268 rows and clustering is seeded, so a single pair of
  folds cannot separate a depth effect from a seed effect. Several seeds per
  depth, and report the spread.

`anthropic-skills:histo-pmhc-benchmark` already scores peptide RMSD and
interface RMSD per method, so a depth can be treated as a method and fed
straight into it.

If some depth turns out to be indistinguishable from 508 on real targets, make
it the automatic WebGL2 fallback and say on the page which depth was used. If
none is, leave the refusal and treat WebGPU as a requirement rather than a
preference.

### Smaller things noticed alongside

- The **extra** MSA stack was not the thing that overflowed and has not been
  checked. At 1,024 rows it is comfortably inside the capacity on the figures
  used here, but the channel width was not confirmed in LocalFold's source, so
  treat it as unverified if the depth is ever raised rather than lowered.
- `MAX_TEXTURE_SIZE` is read from the live context in the driver's message but
  assumed to be 16384 in `webgl2MaxMsaSequences`. A context with a smaller
  texture would fit fewer rows than the helper reports; the helper takes a
  `capacity` argument for that case, and nothing passes one.
