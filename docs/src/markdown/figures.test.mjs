import assert from 'node:assert/strict';
import { test } from 'node:test';
import { markdownToHtml } from 'satteri';
import { figureContext, figureNumbers, figures, letters } from './figures.mjs';

const html = async (md) => {
  const r = await markdownToHtml(md, { hastPlugins: [figures()] });
  return typeof r === 'string' ? r : r.html;
};

test('letters', () => {
  assert.deepEqual([0, 1, 25, 26, 27].map(letters), ['a', 'b', 'z', 'aa', 'ab']);
});

test('figureNumbers follows the closest numbered heading', () => {
  assert.deepEqual(
    figureNumbers([null, '1', '1.4', '1.4', '2']).map((f) => `${f.label} #${f.id}`),
    ['Intro-a #fig-intro-a', '1a #fig-1a', '1.4a #fig-1-4a', '1.4b #fig-1-4b', '2a #fig-2a'],
  );
  assert.deepEqual(
    figureNumbers([null, null]).map((f) => f.id),
    ['fig-1', 'fig-2'],
  );
});

test('lone images become numbered figures; inline images and badges do not', async () => {
  const out = await html(
    [
      '![Map](./a.svg)',
      '## 1. First',
      '![One](./b.png "A caption")',
      '### 1.4. Sub',
      'Text ![icon](./i.png) inline.',
      '[![badge](./b.svg)](https://x.org)',
      '### Takeaway',
      '![Two](./c.png)',
    ].join('\n\n'),
  );
  assert.equal((out.match(/<figure/g) ?? []).length, 3);
  // The label follows the image, and shows even without caption text.
  assert.match(
    out,
    /<figure id="fig-intro-a"[^>]*><img[^>]*><figcaption><a href="#fig-intro-a"[^>]*>Figure Intro-a<\/a><\/figcaption>/,
  );
  assert.match(
    out,
    /id="fig-1a"[^>]*><img[^>]*><figcaption><a href="#fig-1a"[^>]*>Figure 1a<\/a> A caption<\/figcaption>/,
  );
  assert.doesNotMatch(out, /<figcaption hidden/);
  assert.doesNotMatch(out, /title="A caption"/);
  // Takeaway is unnumbered, so the image after it is still in 1.4.
  assert.match(out, /id="fig-1-4a"/);
});

test('a draw.io diagram as a Markdown image fails, lone or inline', async () => {
  await assert.rejects(html('![Map](./img/map.drawio.svg)'), /Use <Diagram/);
  await assert.rejects(html('See [![map](./img/map.drawio.svg)](https://x.org) here.'), /Use <Diagram/);
});

test('a part numbers its figures with the chapter, and the full label names the course', async () => {
  assert.deepEqual(figureContext('hello_nextflow/02_hello_channels'), { name: 'Hello Nextflow', chapter: '2' });
  assert.deepEqual(figureContext('hello_nextflow/00_orientation'), { name: 'Hello Nextflow', chapter: '' });
  assert.deepEqual(figureContext('side_quests/workflows_of_workflows', 'Workflows of Workflows'), {
    name: 'Workflows of Workflows',
    chapter: '',
  });
  assert.deepEqual(figureContext('side_quests/metadata/02_enrich_metadata'), {
    name: 'Metadata and Meta Maps',
    chapter: '2',
  });
  assert.deepEqual(figureContext('training_events'), { name: '', chapter: '' });
  assert.deepEqual(
    figureNumbers([null, '1.1', '1.1'], '2').map((f) => `${f.label} #${f.id}`),
    ['2-a #fig-intro-a', '2-1.1a #fig-1-1a', '2-1.1b #fig-1-1b'],
  );
  const fileURL = new URL('../content/docs/hello_nextflow/02_hello_channels.mdx', import.meta.url);
  const r = await markdownToHtml('### 1.1. One\n\n![x](./a.png)', { hastPlugins: [figures()], fileURL });
  // The page shows the short label; the full one, with the course, is the link's title.
  assert.match(typeof r === 'string' ? r : r.html, /title="Hello Nextflow Figure 2-1\.1a">Figure 2-1\.1a<\/a>/);
});

test('translated pages use the translated word for Figure', async () => {
  const fileURL = new URL('../content/docs/de/hello_nextflow/x.mdx', import.meta.url);
  const r = await markdownToHtml('## 1. Eins\n\n![Bild](./a.png)', { hastPlugins: [figures()], fileURL });
  assert.match(typeof r === 'string' ? r : r.html, />Abbildung 1a<\/a>/);
});
