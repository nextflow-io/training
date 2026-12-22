import { pluginLineNumbers } from '@expressive-code/plugin-line-numbers';
import { defineEcConfig } from '@astrojs/starlight/expressive-code';
import { pluginCodeblocks } from 'starlight-codeblocks/expressive-code';

// Frame colours are Seqera tokens (src/styles/tokens.css), which switch with the theme on their own.
// The editor background comes from Starlight's UI colours: --sl-color-gray-6/-7, i.e. Surface/subtle.
// Syntax colours stay those of Starlight's default themes.
export default defineEcConfig({
  plugins: [pluginLineNumbers(), pluginCodeblocks()],
  defaultProps: { showLineNumbers: false, frame: 'code' },
  styleOverrides: {
    borderRadius: '6px',
    borderColor: 'var(--sq-border-muted)',
    codeFontFamily: "'Roboto Mono', Menlo, monospace",
    // The themes' gutter greys are below 4.5:1 on Surface/subtle in both modes.
    lineNumbers: {
      foreground: 'var(--sq-text-muted)',
      highlightForeground: 'var(--sq-text-default)',
    },
    frames: {
      frameBoxShadowCssValue: 'none',
      editorTabBarBackground: 'var(--sq-surface-subtle)',
      editorTabBarBorderBottomColor: 'var(--sq-border-muted)',
      editorActiveTabBackground: 'var(--sq-surface-subtle)',
      editorActiveTabIndicatorTopColor: 'transparent',
      editorActiveTabIndicatorBottomColor: 'var(--sq-action-accent)',
      editorActiveTabIndicatorHeight: '2px',
      terminalTitlebarBackground: 'var(--sq-surface-subtle)',
      terminalTitlebarBorderBottomColor: 'var(--sq-border-muted)',
    },
  },
});
