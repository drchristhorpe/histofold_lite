import { test, describe } from "node:test";
import assert from "node:assert/strict";

import { multimerFoldOptions, AF2_MULTIMER_DEFAULTS } from "../src/fold.js";

const PMHC = ["M".repeat(274), "B".repeat(99), "FLPSDFFPS"];

describe("multimer fold options", () => {
  test("sets the four fields that make it a multimer fold", () => {
    const options = multimerFoldOptions({ chainSequences: PMHC });
    // Without these the driver folds a complex through the monomer's regime
    // and returns a plausible structure. See web/app.js.
    assert.equal(options.outerProductMeanFirst, true);
    assert.equal(options.positionScale, 20);
    assert.equal(options.chainAware, true);
    assert.deepEqual(options.chainSequences, PMHC);
  });

  test("derives chainLengths from the chains", () => {
    assert.deepEqual(multimerFoldOptions({ chainSequences: PMHC }).chainLengths, [274, 99, 9]);
  });

  test("defaults match LocalFold's own page", () => {
    const options = multimerFoldOptions({ chainSequences: PMHC });
    assert.equal(options.recycles, 3);
    assert.equal(options.randomSeed, 42);
    // 508, not 512: AF2 spends four MSA clusters on templates, and LocalFold's
    // maxMsaConfig makes the same substitution.
    assert.equal(options.maxMsaSequences, 508);
    assert.equal(options.maxExtraSequences, 1024);
  });

  test("asks for no template and no continuation", () => {
    const options = multimerFoldOptions({ chainSequences: PMHC });
    assert.equal(options.template, undefined);
    assert.equal(options.resume, undefined);
    assert.equal(options.resumable, false);
  });

  test("copies the chains rather than aliasing the caller's array", () => {
    const chains = [...PMHC];
    const options = multimerFoldOptions({ chainSequences: chains });
    chains[0] = "CHANGED";
    assert.equal(options.chainSequences[0], PMHC[0]);
  });

  test("overrides are applied and the rest kept", () => {
    const options = multimerFoldOptions({
      chainSequences: PMHC, settings: { recycles: 0, randomSeed: 7 },
    });
    assert.equal(options.recycles, 0);
    assert.equal(options.randomSeed, 7);
    assert.equal(options.maxExtraSequences, AF2_MULTIMER_DEFAULTS.maxExtraSequences);
  });

  test("an unknown setting is refused, not ignored", () => {
    // A dial that silently does nothing is worse than one that errors.
    assert.throws(
      () => multimerFoldOptions({ chainSequences: PMHC, settings: { numRecycles: 3 } }),
      /unknown fold setting\(s\): numRecycles/,
    );
  });

  test("refuses a nonsense setting value", () => {
    assert.throws(() => multimerFoldOptions({ chainSequences: PMHC, settings: { recycles: -1 } }),
      /recycles must be a non-negative number/);
    assert.throws(() => multimerFoldOptions({ chainSequences: PMHC, settings: { recycles: 1.5 } }),
      /recycles must be a whole number/);
    assert.throws(() => multimerFoldOptions({ chainSequences: PMHC, settings: { randomSeed: NaN } }),
      /randomSeed must be a non-negative number/);
  });

  test("refuses a chain list that is not foldable as a complex", () => {
    assert.throws(() => multimerFoldOptions({ chainSequences: [] }), /non-empty array/);
    assert.throws(() => multimerFoldOptions({ chainSequences: ["ACDE"] }), /at least 2 chains/);
    assert.throws(() => multimerFoldOptions({ chainSequences: ["ACDE", ""] }), /chain 2 is not a non-empty string/);
  });

  test("the defaults cannot be mutated by a caller", () => {
    assert.throws(() => { AF2_MULTIMER_DEFAULTS.recycles = 99; }, TypeError);
  });
});
