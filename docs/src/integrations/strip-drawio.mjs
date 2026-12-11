import { readdir, readFile, writeFile } from 'node:fs/promises';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const MODEL = /\scontent="[^"]*"/;

/** Built draw.io SVGs drop the editable model they carry in the root tag's `content` attribute, often half the file. */
export default function stripDrawio() {
  return {
    name: 'strip-drawio',
    hooks: {
      'astro:build:done': async ({ dir, logger }) => {
        const assets = path.join(fileURLToPath(dir), '_astro');
        let saved = 0;
        let count = 0;
        for (const name of await readdir(assets).catch(() => [])) {
          if (!/\.drawio\.[\w-]+\.svg$/.test(name)) continue;
          const file = path.join(assets, name);
          const svg = await readFile(file, 'utf8');
          const stripped = svg.replace(MODEL, '');
          if (stripped === svg) continue;
          await writeFile(file, stripped);
          saved += svg.length - stripped.length;
          count++;
        }
        logger.info(`${count} draw.io SVGs stripped, ${Math.round(saved / 1024)} KiB saved`);
      },
    },
  };
}
