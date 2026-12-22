import starlight from '@astrojs/starlight';
import { satteri } from '@astrojs/markdown-satteri';
import AutoImport from 'astro-auto-import';
import { defineConfig } from 'astro/config';
import { siNextflow } from 'simple-icons';
import codeblocks, { linksValidatorExclude } from 'starlight-codeblocks';
import { nextflow } from 'starlight-codeblocks/adapters/nextflow';
import starlightLinksValidator from 'starlight-links-validator';
import starlightLlmsTxt from 'starlight-llms-txt';
import starlightPageActions from 'starlight-page-actions';
import starlightQuiz from 'starlight-quiz';
import pageMarkdown from './src/integrations/page-markdown.mjs';
import stripDrawio from './src/integrations/strip-drawio.mjs';
import { locales } from './src/locales.mjs';
import { admonitions } from './src/markdown/admonitions.mjs';
import { figures } from './src/markdown/figures.mjs';
import links from './src/markdown/links.mjs';
import { takeaways } from './src/markdown/takeaways.mjs';
import { redirects } from './src/redirects.mjs';
import { sidebar } from './src/sidebar.mjs';

// One build serves one prefix: /development/, /latest/ or /<version>/.
const base = process.env.BASE ?? '/';

const nfCoreModule = ({ name, path }) =>
  path?.includes('nf-core/')
    ? { href: `https://nf-co.re/modules/${name.toLowerCase()}`, kind: 'process', source: 'nf-core modules' }
    : undefined;

export default defineConfig({
  site: 'https://training.nextflow.io',
  base,
  trailingSlash: 'always',
  redirects,
  vite: {
    server: {
      proxy: {
        // The version menu's list: `npm run dev` has no versions of its own.
        // TODO(redesign): training.nextflow.io once it serves the Astro site.
        '/versions.json': { target: 'https://nextflow-training.nextflow.workers.dev', changeOrigin: true },
        // Login needs the Router Worker's /api: run `npm run dev` in worker/ alongside.
        ...(process.env.PUBLIC_LOGIN === 'true' && { '/api': 'http://localhost:8790' }),
      },
    },
  },
  markdown: {
    processor: satteri({
      features: { headingAttributes: true },
      // Runs before Starlight's aside plugin, which is appended after it.
      mdastPlugins: [admonitions()],
      hastPlugins: [links({ base }), figures(), takeaways()],
    }),
  },
  integrations: [
    starlight({
      title: 'Nextflow Training',
      logo: {
        light: './src/assets/nextflow-logo.png',
        dark: './src/assets/nextflow-logo-white.png',
        replacesTitle: true,
      },
      favicon: '/favicon.png',
      defaultLocale: 'root',
      locales,
      sidebar,
      social: [{ icon: 'github', label: 'GitHub', href: 'https://github.com/nextflow-io/training' }],
      editLink: { baseUrl: 'https://github.com/nextflow-io/training/edit/master/docs/' },
      routeMiddleware: './src/routeData.ts',
      // src/pages/404.astro draws the 404 in the normal page layout.
      disable404Route: true,
      customCss: [
        './src/styles/tokens.css',
        './src/styles/theme.css',
        './src/styles/custom.css',
        './src/styles/content.css',
      ],
      components: {
        Head: './src/components/Head.astro',
        Banner: './src/components/Banner.astro',
        EditLink: './src/components/EditLink.astro',
        Header: './src/components/header/Header.astro',
        Hero: './src/components/home/Hero.astro',
        MarkdownContent: './src/components/home/MarkdownContent.astro',
        SiteTitle: './src/components/header/SiteTitle.astro',
        PageSidebar: './src/components/TocResources.astro',
        TableOfContents: './src/components/TableOfContents.astro',
        PageTitle: './src/components/course/PageTitle.astro',
        Sidebar: './src/components/sidebar/Sidebar.astro',
        Footer: './src/components/Consent.astro',
        PageFrame: './src/components/PageFrame.astro',
        ThemeSelect: './src/components/header/ThemeMenu.astro',
      },
      plugins: [
        codeblocks({
          fileIcons: {
            icons: { nextflow: siNextflow.svg },
            files: { '.nf': 'nextflow', 'nextflow.config': 'nextflow' },
            languages: { nextflow: { icon: 'nextflow', colour: '#31C9AC' } },
          },
          runnable: { outputDelay: 60, buttonStyle: 'link' },
          walkthrough: { start: 'last', controls: 'top', stepper: 'auto' },
          markCopy: { auto: true },
          apiLinks: { adapters: [nextflow({ modules: nfCoreModule })] },
        }),
        starlightQuiz({ progressPosition: 'bottom' }),
        starlightLlmsTxt(),
        // No baseUrl: page actions then leave llms.txt to starlight-llms-txt.
        starlightPageActions(),
        // Translated pages link to English fallback pages on purpose.
        starlightLinksValidator({
          // nf4_science/_template links to `{TOOL_A_URL}`-style placeholders on purpose.
          exclude: (link) => linksValidatorExclude(link) || /\{[A-Z_]+\}/.test(link.link),
          errorOnFallbackPages: false,
        }),
      ],
    }),
    // Must come after starlight(): it only injects imports when MDX is already registered.
    AutoImport({
      imports: [
        {
          '@astrojs/starlight/components': [
            'Aside',
            'Tabs',
            'TabItem',
            'Code',
            'Card',
            'CardGrid',
            'LinkCard',
            'LinkButton',
          ],
        },
        { 'starlight-codeblocks/components': ['CodeWalkthrough', 'Scrollycoding', 'Step'] },
        { 'starlight-quiz/components': ['Quiz', 'QuizResults'] },
        './src/components/CourseInfo.astro',
        './src/components/Diagram.astro',
        './src/components/LaunchButtons.astro',
      ],
    }),
    pageMarkdown(Object.keys(locales).filter((l) => l !== 'root')),
    stripDrawio(),
  ],
});
