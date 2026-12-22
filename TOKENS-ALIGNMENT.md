# Seqera colour tokens on training.nextflow.io: alignment report

Branch `explore/color-tokens`, based on `astro-starlight` (the redesign in PR nextflow-io/training#1020).
This is a proof of concept: it tests whether the colour token structure from nextflow-io/website PR #517 and the Figma file "Seqera / Nextflow web" can drive the Astro Starlight site.
It changes colour only. Layout, typography and spacing are untouched.

## Summary

- The three-layer structure (primitives, semantic decisions, site tokens) works in Starlight without forking any Starlight component.
  Every `--sl-color-*` variable Starlight uses now resolves to a Seqera token.
- Most of Starlight's colour roles map directly onto Seqera semantic tokens.
  Starlight's 9-step grey ramp, its accent trio and the blue and purple hues need adapters or have no Seqera counterpart.
- Light mode is visually almost unchanged. Dark mode moves from Starlight's blue-grey to the violet-tinted Seqera neutrals.
- axe-core colour-contrast violations on six representative pages, both themes: **621 before, 0 after**.
  One new failure introduced by the Figma values (links on the dark Warning surface, 3.7:1) is fixed with a site adapter and flagged for design.
- **Recommendation: adopt the structure, with adapters.** Six changes to the shared decision layer would remove most adapters (see [Recommendation](#recommendation)).

## How the POC is built

| File                                                    | Role                                                                                                                                                                                                                                                                                   |
| ------------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `docs/src/styles/tokens.css`                            | New. Layer 1 primitives (`--sq-green-*`, `--sq-neutral-*`, `--sq-red-*`, ...) and layer 2 semantic tokens (`--sq-surface-*`, `--sq-text-*`, `--sq-border-*`, `--sq-action-*`, `--sq-success-*`, ...) for both themes. Framework-agnostic: plain custom properties, no Starlight names. |
| `docs/src/styles/theme.css`                             | Layer 3 training tokens (`--tr-*`, Figma collection Sites/training), then the adapters: the redesign's `--nf-*` names and Starlight's `--sl-color-*` names as aliases of Seqera tokens. All hex values removed.                                                                        |
| `docs/src/styles/custom.css`                            | Asides and admonitions coloured from Success / Warning / Error and the training note tokens.                                                                                                                                                                                           |
| `docs/ec.config.mjs`                                    | Expressive Code frames, tab bars, borders and line numbers use tokens. Syntax themes are unchanged.                                                                                                                                                                                    |
| `Homepage.astro`, `MyCourses.astro`, `AllCourses.astro` | Hardcoded colours replaced with tokens.                                                                                                                                                                                                                                                |
| `astro.config.mjs`                                      | Loads `tokens.css` first.                                                                                                                                                                                                                                                              |

Theme switching is unchanged: Starlight's ThemeProvider and the redesign's theme menu set `data-theme="light|dark"` on `<html>`.
`tokens.css` declares dark on `:root, [data-theme='dark']` and light on `[data-theme='light']`, so tokens follow Starlight's switch with no script changes.
Because the selectors are attributes, not only `:root`, a subtree can force a mode: the homepage's dark band and footer carry `data-theme="dark"`, which mirrors per-frame modes in Figma.

Commits:

| Commit    | Change                                                           |
| --------- | ---------------------------------------------------------------- |
| `ab56951` | Add Seqera colour tokens: primitives and semantic layer          |
| `023e350` | Map Starlight and the redesign's colour names onto Seqera tokens |
| `223ecb9` | Draw Expressive Code frames with Seqera tokens                   |
| `554c4bd` | Colour asides and admonitions with Seqera tokens                 |
| `ed0b2ba` | Replace hardcoded colours in custom components with tokens       |
| `3f6cad3` | Use the brand tint, not Surface/brand, for highlights            |
| `4c34e01` | Fix the remaining colour contrast failures                       |
| `0b46d50` | Keep links readable in dark caution boxes                        |

## Audit

### nextflow.io (PR #517)

- **Base theme**: light on `:root`; dark under `:root[data-theme="dark"]`. An inline script reads `localStorage.theme`.
- **Primitives**: Tailwind's `--color-nextflow-*` and grey utilities, plus dark-only `--sq-*` primitives (neutral 10/70/90/130/140/150/160, a proposed neutral/170, dark-brand).
- **Semantic layer**: dark mode only, as `--dm-*` decision variables. Light mode still uses Tailwind utility classes directly; dark overrides those utilities with `!important`.
- **Code blocks**: Expressive Code with `themeCssSelector` on `[data-theme]` and hex values in `customizeTheme`.
- **DESIGN.md** in the PR describes the three Figma layers and proposes changes (marked ⚑): neutral/170; dark Text/default → neutral/10; dark Text/muted → neutral/70; dark Border/default → neutral/130 (neutral/90 kept as a strong border); tints with `color-mix()`.

### training.nextflow.io (redesign, before this branch)

- **Base theme**: dark on `:root` (Starlight's default), light on `:root[data-theme='light']`. Starlight's ThemeProvider reads `localStorage['starlight-theme']`; the redesign's custom theme menu uses the same key.
- **Colours**: about 40 `--nf-*` hex values in `theme.css`, defined twice (dark, light), and Starlight `--sl-color-*` overrides pointing at them.
- **Hardcoded hex** in `Homepage.astro` (band, footer, CTA), `MyCourses.astro` (avatar), `AllCourses.astro` (badge border), `ec.config.mjs` (a `pick()` helper with hex per theme), `custom.css` (admonition hues, MkDocs Material palette).
- **Pre-existing bug found**: links inside Starlight `:::tip` asides were purple (`--sl-color-asides-text-accent` defaults to Starlight's purple). Fixed here.

### Theme switching compared

|                  | nextflow.io (PR #517)                  | training (Starlight)                         |
| ---------------- | -------------------------------------- | -------------------------------------------- |
| Attribute        | `data-theme="dark"` on `<html>`        | `data-theme="dark"` or `"light"` on `<html>` |
| Default selector | light on `:root`                       | dark on `:root`                              |
| Storage key      | `theme`                                | `starlight-theme`                            |
| Auto (system)    | script resolves `prefers-color-scheme` | ThemeProvider resolves it; `''` means auto   |
| Semantic tokens  | dark only (`--dm-*`)                   | both themes (`--sq-*`, this branch)          |

Both sites use the same attribute name, so one token file can serve both if it declares both themes explicitly, as `tokens.css` does.
The storage keys differ, so a user's choice does not carry across sites. That is a product decision, not a token one.

## Mapping table

Status: **direct match** (one Starlight variable, one Seqera token, same meaning), **needs adapter** (works, but through an alias, a site token or a blend), **gap** (Starlight uses a role Seqera does not define), **conflict** (the two systems disagree on meaning or value).
Values are the ones in Figma's live variables, as implemented.

| Seqera token                                   | Starlight variable(s)                                                                        | Light                               | Dark                                      | Status                                                                                      |
| ---------------------------------------------- | -------------------------------------------------------------------------------------------- | ----------------------------------- | ----------------------------------------- | ------------------------------------------------------------------------------------------- |
| Surface/page `--sq-surface-page`               | `--sl-color-black`, `--sl-color-bg`, `--sl-color-bg-sidebar`                                 | white                               | neutral/160 `#1c1b21`                     | direct match                                                                                |
| Surface/overlay `--sq-surface-overlay`         | `--sl-color-bg-nav`                                                                          | (neutral/30)                        | (neutral/160)                             | conflict: mapped to Surface/page instead, TODO(design)                                      |
| Surface/subtle `--sq-surface-subtle`           | `--sl-color-gray-6`, `--sl-color-gray-7`, `--sl-color-bg-inline-code`; EC editor and tab bar | neutral/10 `#fafafb`                | neutral/150 `#232229`                     | needs adapter: Starlight has two steps (gray-6, gray-7), Seqera one                         |
| Surface/raised `--sq-surface-raised`           | none (menus, cards in custom components)                                                     | white                               | neutral/140 `#2d2c33`                     | gap on Starlight's side; used by custom components                                          |
| Surface/inset `--sq-surface-inset`             | none                                                                                         | neutral/20                          | neutral/160 (= page)                      | conflict: dark value equals page, TODO(design)                                              |
| Text/default `--sq-text-default`               | `--sl-color-white`, `--sl-color-gray-1`, `--sl-color-text`                                   | dark-brand `#201637`                | white                                     | needs adapter: Starlight separates headings (white) from body (gray-1); Seqera has one role |
| Text/muted `--sq-text-muted`                   | `--sl-color-gray-2`                                                                          | neutral/110 `#53525b`               | neutral/50 `#d2d1d5`                      | direct match (dark value disputed, see discrepancies)                                       |
| none                                           | `--sl-color-gray-3`                                                                          | `--tr-text-subtle` neutral/100      | neutral/70                                | gap: tertiary text                                                                          |
| none                                           | `--sl-color-gray-4`                                                                          | `--tr-ramp-mid` neutral/80          | neutral/110                               | gap: mid-ramp grey for icons                                                                |
| Border/default `--sq-border-default`           | `--sl-color-gray-5`                                                                          | neutral/40 `#dddce0`                | neutral/90 `#7c7b82`                      | needs adapter: Starlight uses gray-5 as a border and as a surface                           |
| Border/muted `--sq-border-muted`               | `--sl-color-hairline`, `-hairline-light`, `-hairline-shade`; EC borders                      | neutral/30                          | neutral/110                               | needs adapter: three Starlight hairlines collapse to one                                    |
| Border/focus `--sq-border-focus`               | none (Starlight uses `accent`)                                                               | Green/1000                          | Green/500                                 | gap on Starlight's side; used by custom focus rings                                         |
| Text/link `--sq-text-link`                     | `--sl-color-accent`, `--sl-color-text-accent`                                                | Green/1000 `#065647`                | Green/500 `#31c9ac`                       | needs adapter: Starlight's accent is both link colour and fills                             |
| Brand tint (no shared token)                   | `--sl-color-accent-low`                                                                      | `--tr-tint-bg` Green/100            | Green/600 at 20%                          | gap: no Surface/brand-subtle in Seqera; copied from Sites/nextflow.io nav/active-bg         |
| none                                           | `--sl-color-accent-high`                                                                     | `--tr-accent-strong` Green/1000     | Green/300                                 | gap                                                                                         |
| Surface/brand `--sq-surface-brand`             | none                                                                                         | Green/100                           | Green/1000                                | conflict: too heavy in dark for Starlight's accent-low; used only for the homepage band     |
| Text/inverse `--sq-text-inverse`               | `--sl-color-text-invert`                                                                     | white                               | dark-brand                                | direct match                                                                                |
| Action/bg `--sq-action-bg`                     | `--sl-color-bg-accent`                                                                       | Green/500                           | Green/500                                 | direct match                                                                                |
| Action/bg-hover, Text/on-action, Action/border | none (redesign buttons via `--nf-*`)                                                         | Green/700, dark-brand, Green/500    | Green/400, dark-brand, Green/500          | needs adapter (`--nf-mint*`)                                                                |
| Action/accent `--sq-action-accent`             | none; EC active tab indicator                                                                | Green/800                           | Green/400                                 | needs adapter                                                                               |
| Success/surface, default, text                 | `--sl-color-green-low`, `--sl-color-green`, `--sl-color-green-high`                          | FG/100, FG/600, FG/900              | FG/1000, FG/400, FG/200                   | direct match                                                                                |
| Warning/surface, default, text                 | `--sl-color-orange-low`, `--sl-color-orange`, `--sl-color-orange-high`                       | Yellow/100, Yellow/600, Yellow/1000 | Yellow/1000, Yellow/400, Yellow/200       | direct match (dark surface too heavy; links fail on it, see contrast)                       |
| Error/surface, default, text                   | `--sl-color-red-low`, `--sl-color-red`, `--sl-color-red-high`                                | Red/100, Red/600, Red/800           | Red/1000, Red/400, Red/200                | direct match                                                                                |
| none (no Info role)                            | `--sl-color-blue-low`, `--sl-color-blue`, `--sl-color-blue-high`                             | Starlight default                   | Starlight default                         | gap: used by the AI translation notice                                                      |
| none                                           | `--sl-color-purple-*`                                                                        | Starlight default                   | Starlight default                         | gap: no longer used by asides after this branch                                             |
| none                                           | `--sl-color-backdrop-overlay`                                                                | Starlight default                   | Starlight default                         | gap: modal scrim                                                                            |
| Success / Warning / Error, note                | `--sl-color-asides-*` (per aside)                                                            | as statuses                         | as statuses                               | needs adapter: admonition kinds map to statuses in `custom.css`                             |
| Sites/training note/surface, note/border       | Starlight `:::note`                                                                          | Green/100, Green/500                | Green/500 14% into neutral/160, Green/500 | direct match (site token)                                                                   |
| Sites/training footer/bg, footer/text          | none                                                                                         | neutral/170, white                  | neutral/170, white                        | direct match (site token); neutral/170 is not a Figma primitive                             |
| Disabled/text, Disabled/bg                     | none                                                                                         | neutral/70, neutral/10              | neutral/70, neutral/100                   | unused on training                                                                          |

### What aligned

- Page, muted text, inverse text, primary fill and the three status families map one to one.
- Status families fit Starlight's low / default / high triplet exactly: surface, default, text.
- Figma's Sites/training note and footer tokens fit Starlight's note aside and the redesign's footer.
- The `data-theme` attribute and per-subtree forcing work the same way in both sites.

### What needed adapters

- **Starlight's grey ramp** (`white`, `gray-1` to `gray-7`, `black`) is a ramp, not roles. Two steps (gray-3, gray-4) have no Seqera role and became training tokens built on primitives.
- **Starlight's accent trio** (`accent-low`, `accent`, `accent-high`) means "tint background, link, strong text on tint". Seqera has Text/link but no brand tint surface. Training copies Sites/nextflow.io's nav/active values into `--tr-tint-*`.
- **Three hairlines** collapse to Border/muted.
- **Expressive Code** has its own style API; frames, tabs and line numbers take `var(--sq-*)` strings. Syntax colours stay on Starlight's themes.
- **Admonition kinds** (training has 18 MkDocs-era kinds) map onto Success / Warning / Error / note / subtle in `custom.css`.
- **Dark caution links**: Text/link is 3.7:1 on the dark Warning surface, so links in dark caution boxes use Warning/text. TODO(design).

### What doesn't fit, and why

- **Surface/brand in dark** (Green/1000 `#065647`) is a strong fill, right for a hero band and wrong for highlighted rows and takeaways. Starlight's `accent-low` needs a quiet tint.
- **Surface/overlay** is described for nav bars but its value is unclear, and on training the header must match the page. Not used.
- **Surface/inset in dark** equals Surface/page, so it cannot mark an inset area.
- **Info, purple, slate hues**: the redesign's `info`, `example` and `optional` admonitions and Starlight's blue and purple have no Seqera ramp. Left as they were. TODO(design).
- **Action/bg-emphasis in dark** (dark-brand) is 1.0:1 on the page. Not used.

### Left hardcoded

| Where                                                         | Why                                                             |
| ------------------------------------------------------------- | --------------------------------------------------------------- |
| Shadows in `theme.css` (`rgba()`)                             | No shadow tokens in Figma. Not colour roles.                    |
| File icon colour `'#31C9AC'` in `astro.config.mjs`            | Passed to a build-time plugin that does not read CSS.           |
| Expressive Code syntax colours                                | Syntax themes are out of scope; no Figma syntax palette.        |
| `info`, `example`, `optional` admonition hues in `custom.css` | No Seqera ramp. TODO(design).                                   |
| Homepage band card, band icon, header avatar                  | Use primitives directly; no semantic role exists. TODO(design). |
| Starlight blue, purple, backdrop overlay                      | No Seqera role.                                                 |

## Discrepancies

### PR #517 code vs Figma

| Topic                 | PR #517                                               | Figma                                                                                                              | This branch                                         |
| --------------------- | ----------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------ | --------------------------------------------------- |
| Dark Text/default     | neutral/10 (proposal)                                 | white                                                                                                              | Figma value; PR value behind a flag                 |
| Dark Text/muted       | neutral/70 (proposal)                                 | neutral/50                                                                                                         | Figma value; PR value behind a flag                 |
| Dark Border/default   | neutral/130 (proposal); neutral/90 as a strong border | neutral/90                                                                                                         | Figma value; PR value behind a flag                 |
| neutral/170 `#141318` | primitive                                             | only an unbound hex in Sites footer/bg                                                                             | primitive, TODO(design)                             |
| Primitive names       | `--sq-neutral-*`, Tailwind `--color-nextflow-*`       | code syntax `--color-gray-100..1000` (index differs from neutral index; skips neutral/20) and `--color-nextflow-*` | `--sq-<ramp>-<step>` with Figma's neutral numbering |
| Semantic names        | `--dm-*`, dark only                                   | code syntax `--surface-page`, `--text-default`, `--interactive-cta-bg`, `--state-disabled-*`                       | `--sq-<group>-<role>` from Figma variable names     |
| Light semantic tokens | not implemented (Tailwind utilities)                  | defined                                                                                                            | implemented                                         |

The flagged values are not picked silently: `tokens.css` ships Figma's values and a comparison block.
To compare, run this in the browser console after the page loads:

```js
document.documentElement.dataset.sqProposal = "pr517";
```

Setting the attribute before the page parses does not work; Starlight's theme script rewrites `<html>` attributes.

### Figma vs Figma

- The **Variables spec page** (frame 2452:677) still uses legacy `Grey/100`–`Grey/1200` names and values (`#F7F7F7` … `#181818`). The live variables use `neutral/10`–`neutral/160`. The spec page is stale.
- The spec page lists Success/text as FG/800 and Warning/text as Yellow/900; the bound variables are FG/900 and Yellow/1000. This branch uses the bound values.
- **Surface/hover, Border/hover (dark), Text/on-emphasis** exist, but their values could not be read through the Figma API. Values chosen and marked TODO(design).
- **Surface/overlay** values are only visible through the stale Grey names.
- The **light-row nextflow.io installer** in "Training — token exploration" shows Text/link `#31c9ac`, because its frame is forced into dark mode.

### Starlight vs Seqera

- Starlight's ramp is ordered by lightness and flips per theme; Seqera's tokens are named by role. Several Starlight steps are used for two roles (gray-5 as border and surface; accent as link and fill).
- Starlight's tip aside links used purple by default. Fixed here.
- Starlight defaults to dark on `:root`; nextflow.io defaults to light. Declaring both themes explicitly in `tokens.css` makes the default irrelevant.

## Contrast results

### Method

- **axe-core** `color-contrast` rule, run with Playwright on six pages in both themes: `/`, `/hello_nextflow/`, `/hello_nextflow/01_hello_world/`, `/side_quests/essential_scripting_patterns/`, `/nfcore_use/00_orientation/`, `/envsetup/02_local/`. Search dialog checked on a production build.
- **Token matrix**: every text, link and interactive pair the site uses, computed from token values (WCAG 2.1 relative luminance).

### axe-core

|                            | Light | Dark | Total |
| -------------------------- | ----- | ---- | ----- |
| Before (`astro-starlight`) | 318   | 303  | 621   |
| After (this branch)        | 0     | 0    | 0     |
| Search dialog, after       | 0     | 0    | 0     |

The failures before were:

| Element                                     | Before                                                        | Ratio      | Fixed by                                                     |
| ------------------------------------------- | ------------------------------------------------------------- | ---------- | ------------------------------------------------------------ |
| Expressive Code line numbers                | `#788b94` on `#fbfbfb` (light), `#63798b` on `#1e2127` (dark) | 3.42, 3.56 | Line numbers use Text/muted                                  |
| Line numbers in `step` (walkthrough) blocks | `#656474` on `#e2e2e2`, `#899dad` on `#32353a`                | 4.46, 4.39 | Same                                                         |
| Admonition titles (`abstract`, `info`)      | `#0780be` on `#e8f8ff`                                        | 3.98       | Titles mixed at 55% towards text; abstract uses Text/default |
| Link "Nextflow versions" in a note          | Green/900 on Green/100                                        | 4.43       | Links use Text/link (Green/1000)                             |

### Token matrix

Ratios for text need 4.5:1, focus indicators and active markers 3:1.

| Pair                                              | Light | Dark (Figma)             | Dark (PR #517) |
| ------------------------------------------------- | ----- | ------------------------ | -------------- |
| Text/default on Surface/page                      | 17.05 | 17.10                    | 16.39          |
| Text/muted on Surface/page                        | 7.70  | 11.25                    | 6.89           |
| Text/muted on Surface/raised                      | 7.70  | 9.10                     | –              |
| Subtle text (`--tr-text-subtle`) on page          | 5.27  | 6.89                     | –              |
| Text/link on Surface/page                         | 8.64  | 8.21                     | –              |
| Text/link on Surface/subtle                       | 8.29  | 7.57                     | –              |
| Text/link on brand tint                           | 7.75  | 5.77                     | –              |
| Tint text on brand tint (badges, active nav)      | 7.75  | 7.76                     | –              |
| Text/on-action on Action/bg                       | 8.19  | 8.19                     | –              |
| Text/on-action on Action/bg-hover                 | 6.06  | 9.28                     | –              |
| Text/inverse on Text/link (current page)          | 8.64  | 8.19                     | –              |
| Note title on note surface                        | 7.75  | 6.35                     | –              |
| Success/text on Success/surface                   | 5.21  | 7.23                     | –              |
| Text/link on Success/surface                      | 7.66  | 4.68                     | –              |
| Warning/text on Warning/surface                   | 7.11  | 6.28                     | –              |
| **Text/link on Warning/surface**                  | 7.93  | **3.72 fail**            | –              |
| Warning/text as link on Warning/surface (adapter) | –     | 6.28                     | –              |
| Error/text on Error/surface                       | 5.67  | 7.99                     | –              |
| Text/link on Error/surface                        | 7.29  | 6.00                     | –              |
| Footer text on footer                             | 18.48 | 18.48                    | –              |
| Footer muted text on footer                       | –     | 12.17                    | 7.45           |
| Border/focus on page                              | 8.64  | 8.21                     | –              |
| Action/accent (active tab) on page                | 3.71  | 9.30                     | –              |
| Homepage band: Text/default on Surface/brand      | –     | 8.64                     | –              |
| Homepage band: Text/emphasized on Surface/brand   | –     | **4.15 fail** (not used) | –              |

Below 3:1 for non-text UI (WCAG 1.4.11). Advisory, because every affected control also has a label or text:

| Pair                                  | Light | Dark (Figma) | Dark (PR #517) |
| ------------------------------------- | ----- | ------------ | -------------- |
| Action/bg fill on Surface/page        | 2.08  | 8.21         | –              |
| Border/default on Surface/page        | 1.36  | 4.08         | 1.52           |
| Border/hover on Surface/page          | 1.89  | 6.89         | –              |
| Disabled/text on Disabled/bg (exempt) | 2.38  | 2.12         | –              |

### Failures to resolve in design

1. **Text/link on dark Warning/surface: 3.72:1.** Patched on training (links use Warning/text). The fix belongs in the decision layer: a lighter dark Warning/surface, or a rule that links take the status text colour on status surfaces.
2. **Text/emphasized on dark Surface/brand: 4.15:1.** Not used on training; the band eyebrow uses Green/300 instead.
3. **Border/default in light: 1.36:1.** Fine for card outlines, too weak if it is ever the only boundary of an input or button.
4. **Action/bg fill on a light page: 2.08:1.** Fine for labelled buttons; never use the fill alone to mark state.

## Visual check

Screenshots of home, a course index, a lesson with code, a lesson with asides, a table and the search dialog in both themes, before and after, plus the PR #517 variant, were taken in the session.
They are not committed. The main findings:

- **Light**: essentially unchanged. Greys move slightly towards violet; admonition titles are darker.
- **Dark**: page moves from `#17191e` blue-grey to `#1c1b21` violet-grey. Matches the Figma frame "Training — token exploration / dark" closely.
- **Dark Border/default (neutral/90)** makes card, chip and table outlines heavy. The PR #517 value (neutral/130) looks closer to the redesign.
- **Dark Warning and Success surfaces** (Yellow/1000, FG/1000) are saturated and draw more attention than the content. This confirms the PR #517 critique.
- **Dark Text/muted (neutral/50)** is barely distinct from Text/default (11.3:1 vs 17.1:1). The PR #517 value (neutral/70, 6.9:1) gives a visible hierarchy and still passes.

## TODO(design) list

Every value chosen for this POC because Figma was missing or ambiguous. All are marked `TODO(design)` in code.

| Token                                           | Chosen                                                        | Question                                                                               |
| ----------------------------------------------- | ------------------------------------------------------------- | -------------------------------------------------------------------------------------- |
| `--sq-neutral-170`                              | `#141318`                                                     | Add as a Figma primitive?                                                              |
| Surface/inset, dark                             | neutral/160 (= page)                                          | Needs a distinct value.                                                                |
| Surface/overlay                                 | neutral/160 dark, neutral/30 light                            | Values only visible under stale Grey names. Training uses Surface/page for the header. |
| Surface/hover                                   | neutral/140 dark, neutral/20 light                            | Value unreadable.                                                                      |
| Text/on-emphasis, dark                          | white                                                         | Value unreadable.                                                                      |
| Border/hover, dark                              | neutral/70                                                    | Value unreadable.                                                                      |
| Action/bg-emphasis, dark                        | dark-brand                                                    | 1.0:1 on page. Not used.                                                               |
| Text/default, Text/muted, Border/default (dark) | Figma values; PR #517 values behind `data-sq-proposal`        | Pick one set.                                                                          |
| `--tr-tint-*` (brand tint)                      | Green/600 20% / Green/300 dark; Green/100 / Green/1000 light  | Promote to a shared Surface/brand-subtle + Text/on-brand-subtle?                       |
| `--tr-hero-grid`                                | Green/300 7% dark, Green/1000 8% light                        | No grid colour in Figma.                                                               |
| `--tr-card-tint`, `--tr-tint-border`            | Green/600 6%, Green/1000 dark; Green/200 20%, Green/200 light | Not in Figma.                                                                          |
| Dark caution link colour                        | Warning/text                                                  | See contrast failure 1.                                                                |
| `info`, `example`, `optional` admonitions       | previous hues                                                 | Add an Info role, or map them to note / subtle?                                        |
| Homepage band lede                              | Text/default (was Green/100)                                  | Text/muted reads grey on green.                                                        |
| Homepage band card, band icon; header avatar    | primitives                                                    | No role for translucent card or inverted tile on Surface/brand.                        |

## Recommendation

**Adopt the structure as-is; consume it through adapters.**
The three layers, the `--sq-` naming and the `data-theme` contract work in Starlight with only CSS changes, and the same `tokens.css` could load on nextflow.io unchanged.
Adapters are needed, and expected: Starlight's ramp and the redesign's `--nf-*` names are site concerns and belong in each site's adapter file.

The decision layer should change in six places before both sites adopt it:

1. **Add Surface/brand-subtle (and text on it).** Both sites already define the same tint locally (nav/active-bg in Sites/nextflow.io, `--tr-tint-*` here).
2. **Add Border/strong**, and settle dark Border/default: neutral/130 for outlines, neutral/90 as Border/strong.
3. **Lighten the dark status surfaces**, or define them as tints (for example 15–20% of the status colour into Surface/page). This also fixes the caution link failure.
4. **Decide dark Text/default and Text/muted.** The PR #517 values give a clearer hierarchy and pass AA.
5. **Fix the Figma file**: update the stale spec page (Grey → neutral), align code syntax with the names used in code, expose Surface/hover, Border/hover and Text/on-emphasis values, give Surface/inset a dark value, make neutral/170 a primitive.
6. **Consider an Info role** (or decide that note covers it). Starlight and the training admonitions need one.

None of these change the structure. They add or adjust decision tokens.
