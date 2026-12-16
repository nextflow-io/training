import * as vscode from 'vscode';
import { siteBase, Step } from './course';

export const WEB_TYPE = 'nextflowTraining.web';

interface Deps {
  extensionUri: vscode.Uri;
  current(): Step | undefined;
  done(page: string): string[];
  check(page: string, stepId: string, done: boolean): void;
  run(command: string): void;
}

let deps: Deps;
let panel: vscode.WebviewPanel | undefined;
/** The page in the iframe, as the site last reported it. */
let page: string | undefined;
/** The site answered with `nf-training:ready`, so it understands `goto`. */
let ready = false;

export const isWeb = (t: vscode.Tab) =>
  t.input instanceof vscode.TabInputWebview && t.input.viewType.endsWith(WEB_TYPE);

export function init(d: Deps) {
  deps = d;
  return vscode.window.registerWebviewPanelSerializer(WEB_TYPE, {
    async deserializeWebviewPanel(p) {
      adopt(p);
    },
  });
}

export function show(viewColumn: vscode.ViewColumn) {
  if (panel) {
    panel.reveal(undefined, true);
    return sync();
  }
  adopt(
    vscode.window.createWebviewPanel(
      WEB_TYPE,
      'Training',
      { viewColumn, preserveFocus: true },
      { enableScripts: true, retainContextWhenHidden: true },
    ),
  );
}

function adopt(p: vscode.WebviewPanel) {
  panel = p;
  page = undefined;
  ready = false;
  p.iconPath = {
    light: vscode.Uri.joinPath(deps.extensionUri, 'media', 'strip-light.svg'),
    dark: vscode.Uri.joinPath(deps.extensionUri, 'media', 'strip-dark.svg'),
  };
  p.webview.options = { enableScripts: true };
  p.onDidDispose(() => (panel = undefined));
  p.webview.onDidReceiveMessage(
    (m: { type?: string; page?: string; stepId?: string; done?: boolean; command?: string }) => {
      if (m.type === 'nf-training:ready') {
        page = m.page;
        ready = true;
        sendState();
        const s = deps.current();
        if (s && s.page === page) post({ type: 'nf-training:goto', stepId: s.id, anchor: s.anchor });
      } else if (m.type === 'nf-training:check' && page && m.stepId) {
        deps.check(page, m.stepId, !!m.done);
      } else if (m.type === 'nf-training:run' && typeof m.command === 'string') {
        deps.run(m.command);
      }
    },
  );
  sync();
}

/** Shows the current step: a `goto` within the loaded page, a reload otherwise. */
export function sync() {
  const s = deps.current();
  if (!panel || !s) return;
  if (ready && s.page === page) return post({ type: 'nf-training:goto', stepId: s.id, anchor: s.anchor });
  page = s.page;
  ready = false;
  panel.title = `Training: ${s.pageTitle}`;
  panel.webview.html = html(`${s.url}?embed=vscode#${s.anchor}`);
}

export function sendState() {
  if (panel && page && ready) post({ type: 'nf-training:state', done: deps.done(page) });
}

const post = (m: object) => void panel?.webview.postMessage(m);

function html(src: string) {
  const origin = siteBase().origin;
  const nonce = Math.random().toString(36).slice(2);
  return /* html */ `<!DOCTYPE html>
<html><head><meta charset="UTF-8">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; frame-src ${origin}; style-src 'unsafe-inline'; script-src 'nonce-${nonce}';">
<style>html, body, iframe { margin: 0; padding: 0; border: 0; width: 100%; height: 100%; display: block; overflow: hidden; }</style>
</head><body>
<iframe id="site" src="${src.replace(/"/g, '&quot;')}" allow="clipboard-write"></iframe>
<script nonce="${nonce}">
  const vscode = acquireVsCodeApi();
  const site = document.getElementById('site');
  const origin = ${JSON.stringify(origin)};
  const ours = d => typeof d?.type === 'string' && d.type.startsWith('nf-training:');
  window.addEventListener('message', e => {
    if (!ours(e.data)) return;
    if (e.source === site.contentWindow) {
      if (e.origin === origin) vscode.postMessage(e.data);
    } else {
      site.contentWindow.postMessage(e.data, origin);
    }
  });
</script>
</body></html>`;
}
