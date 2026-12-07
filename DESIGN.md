# DESIGN.md: Nextflow web properties

Draft outline, colour section only.
Shared by nextflow.io and training.nextflow.io; intended to move to a shared location once agreed.
Framework-agnostic: it describes tokens as CSS custom properties and says how each site consumes them, not how a framework should be configured.

Open items are marked TODO(design). Background and evidence: `TOKENS-ALIGNMENT.md`.

## 1. Colour

### 1.1. Sources of truth

- **Figma**: file "Seqera / Nextflow web", collections Seqera/Primitives, Seqera/Decision Colors (modes Light, Dark), Sites/<site>.
- **Code**: one token file, `tokens.css`, generated from (or checked against) Figma. Sites never redefine a primitive or a semantic token.
- When Figma and code disagree, Figma's bound variable values win over spec pages, and the disagreement is logged here until fixed.

### 1.2. Token layers

| Layer                  | What it holds                                                                                                         | Changes with theme? | Who may use it                 |
| ---------------------- | --------------------------------------------------------------------------------------------------------------------- | ------------------- | ------------------------------ |
| 1. Primitives          | Raw colour ramps: brand green, neutral, red, yellow, functional green, white, dark-brand                              | No                  | Layer 2 and 3 definitions only |
| 2. Semantic (decision) | Roles: surface, text, border, action, disabled, status                                                                | Yes (Light, Dark)   | All components on all sites    |
| 3. Site                | Roles one site needs and no other: hero, footer, note, nav                                                            | Yes                 | That site's components         |
| Adapters               | A framework's own variable names (Starlight `--sl-color-*`, Tailwind theme, Expressive Code) pointing at layer 2 or 3 | Inherited           | That framework only            |

Rules:

- Components reference layer 2 first, layer 3 if no semantic role fits, layer 1 never.
- A layer-3 token that two sites define with the same values is promoted to layer 2.
- A primitive used directly in a component is a missing role: log it as TODO(design).
- Adapters contain only `var()` references, no hex values.

### 1.3. Naming

| Layer      | Pattern               | Examples                                                                                                    |
| ---------- | --------------------- | ----------------------------------------------------------------------------------------------------------- |
| Primitives | `--sq-<ramp>-<step>`  | `--sq-green-500`, `--sq-neutral-160`, `--sq-red-1000`, `--sq-white`, `--sq-dark-brand`                      |
| Semantic   | `--sq-<group>-<role>` | `--sq-surface-page`, `--sq-text-muted`, `--sq-border-focus`, `--sq-action-bg-hover`, `--sq-warning-surface` |
| Site       | `--<site>-<role>`     | `--tr-note-surface`, `--tr-footer-bg`, `--nf-installer-bg`                                                  |

- `<ramp>-<step>` follows Figma's primitive names exactly (`neutral/160` → `--sq-neutral-160`). Steps go from light (low) to dark (high) in every ramp.
- `<group>-<role>` follows Figma's decision variable path, lower-cased, `/` replaced by `-` (`Action/bg-hover` → `--sq-action-bg-hover`).
- Figma's "code syntax" field on every variable holds the CSS name above. TODO(design): it currently holds `--color-gray-*`, `--surface-page` and similar.
- Site prefixes: `--tr-` training, `--nf-` reserved for nextflow.io site tokens. TODO: training's redesign uses `--nf-*` as component aliases; rename them to avoid a clash.

### 1.4. Semantic roles

Groups and roles in layer 2. Values live in Figma and `tokens.css`, not here.

- **Surface**: page, subtle, raised, inset, overlay, hover, brand, invert. Proposed: brand-subtle.
- **Text**: default, muted, inverse, link, emphasized, on-action, on-emphasis. Proposed: on-brand-subtle.
- **Border**: default, muted, focus, hover. Proposed: strong.
- **Action**: bg, bg-hover, bg-emphasis, border, accent.
- **Disabled**: text, bg.
- **Status** (success, warning, error): surface, border, default, text. Proposed: info.

Each role states its intended pairs, for example "Text/muted on Surface/page, subtle or raised".
A role pair used anywhere must meet WCAG 2.1 AA in both modes: 4.5:1 for text, 3:1 for focus indicators and the only visual cue of a control's state.

### 1.5. Light and dark

- Every semantic and site token has a value in both modes. No token is "light only" or "dark only".
- Primitives never change by mode. Only layers 2 and 3 do.
- Mode is set by `data-theme="light"` or `data-theme="dark"` on `<html>`. The token file declares both explicitly:

  ```css
  :root,
  [data-theme="dark"] {
    /* dark values */
  }
  [data-theme="light"] {
    /* light values */
  }
  ```

  Which mode is the default when no attribute is set is each site's choice; the token file does not depend on it.

- `prefers-color-scheme` is resolved by each site's theme script into the attribute. Tokens never use the media query directly.
- **Forced subtrees**: any element may carry `data-theme` to force a mode for its children (a dark band on a light page). This matches per-frame modes in Figma.
- Dark is not an inversion of light. Dark surfaces step up in lightness for elevation (page < subtle < raised); status surfaces are quiet tints, not saturated fills. TODO(design): current dark status surfaces are too strong.
- Text on a coloured surface uses that surface's paired text role (Warning/text on Warning/surface), including links when Text/link fails the pair. TODO(design): confirm as a rule.
- Tints may be defined with `color-mix()` from primitives (`color-mix(in srgb, var(--sq-green-500) 14%, var(--sq-neutral-160))`). The result must be listed with its computed hex in Figma.

### 1.6. How each site consumes tokens

**Both sites**

- Load `tokens.css` before any other stylesheet.
- Keep site tokens and adapters in one site file (`theme.css` on training).
- Check contrast in both modes with axe-core on key pages in CI or before release.

**training.nextflow.io (Astro Starlight)**

- Starlight's `--sl-color-*` variables are an adapter: each points at a semantic or site token. Starlight components are not forked.
- Starlight's grey ramp (`gray-1` to `gray-7`) and accent trio (`accent-low`, `accent`, `accent-high`) map to roles; steps with no role use site tokens.
- Expressive Code frames take `var(--sq-*)` in `styleOverrides`. Syntax colours stay on the code theme.
- Asides and admonitions map to note (site), Success, Warning, Error, or Surface/subtle.
- Theme script: Starlight's ThemeProvider (`localStorage['starlight-theme']`).

**nextflow.io (Astro, Tailwind)**

- Tailwind's theme colours are an adapter: `theme.extend.colors` (or `@theme` in Tailwind 4) entries point at `var(--sq-*)`, so utilities such as `bg-surface-page` follow the mode with no `dark:` variants.
- Replace `--dm-*` dark-only overrides and `!important` utility overrides with semantic tokens in both modes.
- Expressive Code as on training.
- Theme script: inline script (`localStorage.theme`). TODO: decide whether both sites share one key.

### 1.7. Changing a colour

1. Change the variable in Figma (primitive or decision), both modes.
2. Update `tokens.css` and the computed-hex list.
3. Run the contrast check on both sites.
4. Log any new adapter or TODO(design) in this section.

### 1.8. Open decisions

- TODO(design): dark Text/default and Text/muted (Figma: white, neutral/50; PR #517: neutral/10, neutral/70).
- TODO(design): dark Border/default (neutral/90 or neutral/130) and a Border/strong role.
- TODO(design): Surface/brand-subtle and its text role, replacing the sites' local brand tints.
- TODO(design): lighter dark status surfaces; an Info status.
- TODO(design): dark values for Surface/inset, Surface/hover, Border/hover, Text/on-emphasis, Action/bg-emphasis.
- TODO(design): neutral/170 as a primitive.
- TODO(design): update the Figma spec page (Grey → neutral) and the code syntax names.
