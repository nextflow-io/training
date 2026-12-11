import assert from 'node:assert/strict';
import { test } from 'node:test';
import { mdxToJs } from 'satteri';
import { resolveSteps, steps } from './steps.mjs';

test('steps get section/position IDs, skipping code and inline Instructions', async () => {
  const src = [
    '<Instruction>Before any heading.</Instruction>',
    '## 1. One {#one}',
    '<Instruction file="a.nf" line={3}>Edit `a.nf`:</Instruction>',
    '##### Not a section',
    '<Instruction terminal>Run it.</Instruction>',
    '```mdx',
    '<Instruction>In code</Instruction>',
    '```',
    '### 1.1. Two',
    'Some <Instruction>inline</Instruction> text.',
    '<Instruction id="pinned" terminal="nextflow run a.nf">Pinned.</Instruction>',
    '<Instruction>Second in two.</Instruction>',
  ].join('\n\n');
  const { data } = await mdxToJs(src, {
    hastPlugins: [steps()],
    features: { headingAttributes: true },
    data: { astro: { frontmatter: {} } },
  });
  const headings = [
    { depth: 2, slug: 'one', text: '1. One' },
    { depth: 5, slug: 'not-a-section', text: 'Not a section' },
    { depth: 3, slug: '11-two', text: '1.1. Two' },
  ];
  assert.deepEqual(resolveSteps(headings, data.astro.frontmatter.steps), [
    { id: '_top/1', heading: -1, text: 'Before any heading.' },
    { id: 'one/1', heading: 0, text: 'Edit a.nf:', file: 'a.nf', line: 3 },
    { id: 'one/2', heading: 0, text: 'Run it.', terminal: true },
    { id: 'pinned', heading: 2, text: 'Pinned.', terminal: 'nextflow run a.nf' },
    { id: '11-two/2', heading: 2, text: 'Second in two.' },
  ]);
  assert.throws(() => resolveSteps([headings[0]], data.astro.frontmatter.steps), /heading 2/);
});
