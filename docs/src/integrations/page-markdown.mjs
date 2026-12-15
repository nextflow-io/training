import { copyFile, mkdir, readdir, readFile, rm, writeFile } from 'node:fs/promises';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

async function* markdownFiles(dir, root = dir) {
  for (const entry of await readdir(dir, { withFileTypes: true })) {
    const p = path.join(dir, entry.name);
    if (entry.isDirectory()) yield* markdownFiles(p, root);
    else if (entry.name.endsWith('.md')) yield path.relative(root, p);
  }
}

/**
 * Finishes the .md version of each page that starlight-page-actions writes. Fallback pages (English
 * content under a locale) get the English copy, as the plugin only writes pages with a source file.
 * Then every page gets the frontmatter from src/pages/md-frontmatter.json.ts.
 */
export default function pageMarkdown(locales) {
  return {
    name: 'page-markdown',
    hooks: {
      'astro:build:done': async ({ dir, logger }) => {
        const dist = fileURLToPath(dir);
        const english = [];
        for await (const file of markdownFiles(dist)) {
          if (!locales.includes(file.split(path.sep)[0].replace(/\.md$/, ''))) english.push(file);
        }
        let copied = 0;
        for (const locale of locales) {
          for (const file of english) {
            // The page actions ask for `/<base>/<locale>.md` on a locale's home page.
            const target = file === 'index.md' ? path.join(dist, `${locale}.md`) : path.join(dist, locale, file);
            try {
              await copyFile(path.join(dist, file), target, 1); // COPYFILE_EXCL: never overwrite a translation
              copied++;
            } catch (e) {
              if (e.code === 'ENOENT') {
                await mkdir(path.dirname(target), { recursive: true });
                await copyFile(path.join(dist, file), target, 1);
                copied++;
              } else if (e.code !== 'EEXIST') throw e;
            }
          }
        }
        logger.info(`${copied} fallback Markdown files`);

        const manifest = path.join(dist, 'md-frontmatter.json');
        const frontmatter = JSON.parse(await readFile(manifest, 'utf-8'));
        await rm(manifest);
        let added = 0;
        // Files without an entry are templates, or translations left out of the build.
        for await (const file of markdownFiles(dist)) {
          const yaml = frontmatter[file.split(path.sep).join('/')];
          if (!yaml) continue;
          const target = path.join(dist, file);
          await writeFile(target, yaml + (await readFile(target, 'utf-8')));
          added++;
        }
        logger.info(`Frontmatter added to ${added} Markdown files`);
      },
    },
  };
}
