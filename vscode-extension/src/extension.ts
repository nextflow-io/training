import * as vscode from 'vscode';
import { Course, CourseInfo, loadCourse, loadCourses, shortTitle, siteBase, Step } from './course';
import * as web from './web';

const VIEW_TYPE = 'nextflowTraining.strip';
const COURSES_TYPE = 'nextflowTraining.courses';

let ctx: vscode.ExtensionContext;
let panel: vscode.WebviewPanel | undefined;
/** The strip's second tab, left of the instruction: the course, with a row of courses to switch to. */
let coursesPanel: vscode.WebviewPanel | undefined;
let restore: vscode.StatusBarItem;
let courses: CourseInfo[] | undefined;
let course: Course | undefined;
let pos = 0;
let error: string | undefined;

const current = (): Step | undefined => course?.steps[pos];
const doneKey = () => `done/${course?.id}`;
const doneSet = () => new Set(ctx.globalState.get<string[]>(doneKey(), []));

export function activate(context: vscode.ExtensionContext) {
  ctx = context;
  restore = vscode.window.createStatusBarItem(vscode.StatusBarAlignment.Left, 1000);
  restore.text = '$(mortar-board) Training';
  restore.tooltip = 'Show the training strip';
  restore.command = 'nextflowTraining.showStrip';

  const cmd = (id: string, fn: () => unknown) => vscode.commands.registerCommand(`nextflowTraining.${id}`, fn);
  ctx.subscriptions.push(
    restore,
    cmd('showStrip', show),
    cmd('hideStrip', () => panel?.dispose()),
    cmd('chooseCourse', chooseCourse),
    cmd('jumpTo', jumpTo),
    cmd('next', next),
    cmd('previous', () => go(pos - 1)),
    cmd('openWebPage', openWeb),
    cmd('resetProgress', resetProgress),
    web.init({
      extensionUri: ctx.extensionUri,
      current,
      done: (page) => [...doneSet()].filter((k) => k.startsWith(`${page}#`)).map((k) => k.slice(page.length + 1)),
      check: (page, stepId, done) => {
        const key = `${page}#${stepId}`;
        if (course?.steps.some((s) => s.key === key)) setDone(key, done);
      },
      run: (command) => void terminal(current()?.dir ?? '', command),
    }),
    vscode.window.onDidChangeActiveTextEditor(async () => {
      const info = !course && courses?.find((c) => c.id === guessCourse());
      if (!info) return;
      await selectCourse(info).catch(() => {});
      update();
      web.sync();
    }),
    vscode.window.tabGroups.onDidChangeTabs(checkMerged),
    vscode.window.tabGroups.onDidChangeTabGroups(checkMerged),
    vscode.workspace.onDidChangeConfiguration((e) => {
      if (e.affectsConfiguration('nextflowTraining.siteUrl')) load();
      if (e.affectsConfiguration('workbench.editor.showTabs')) update();
    }),
  );

  // A strip tab restored by the window is revived by the serializer; don't open a second one.
  // Rebuilt rather than revived: VS Code only revives a webview tab once it is shown, so a restored strip can't be
  // checked or repaired reliably. Position and progress live in globalState.
  rebuild();
  load();
}

async function load() {
  courses = course = error = undefined;
  update();
  try {
    courses = await loadCourses();
    const info = courses.find((c) => c.id === (ctx.globalState.get<string>('course') ?? guessCourse()));
    if (info) {
      await selectCourse(info);
      void trainingTerminal(info.dir);
    }
  } catch (e) {
    error = `${e instanceof Error ? e.message : e} (${siteBase().href})`;
  }
  update();
  updateCourses();
  web.sync();
}

/** The course whose scripts folder holds an open file (the deepest folder wins: `side-quests/debugging` over `side-quests`). */
function guessCourse() {
  const root = vscode.workspace.workspaceFolders?.[0]?.uri.path;
  if (!root || !courses) return;
  const paths = vscode.window.tabGroups.all.flatMap((g) =>
    g.tabs.map((t) => (t.input instanceof vscode.TabInputText ? t.input.uri.path : '')),
  );
  const matches = courses.filter((c) => paths.some((p) => p.startsWith(`${root}/${c.dir}/`)));
  return matches.sort((a, b) => b.dir.length - a.dir.length)[0]?.id;
}

async function selectCourse(info: CourseInfo) {
  course = await loadCourse(info);
  await ctx.globalState.update('course', info.id);
  const key = ctx.globalState.get<string>(`pos/${info.id}`);
  pos = Math.max(
    0,
    course.steps.findIndex((s) => s.key === key),
  );
  updateCourses();
}

async function chooseCourse() {
  if (!courses) return load();
  const pick = await vscode.window.showQuickPick(
    courses.map((c) => ({
      label: c.title,
      description: c.id === course?.id ? 'current' : c.dir,
      info: c,
    })),
    { placeHolder: 'Choose a training course' },
  );
  if (!pick) return;
  try {
    await selectCourse(pick.info);
  } catch (e) {
    vscode.window.showErrorMessage(`Could not load ${pick.info.title}: ${e instanceof Error ? e.message : e}`);
  }
  update();
  web.sync();
}

async function go(i: number) {
  if (!course) return;
  pos = Math.min(Math.max(i, 0), course.steps.length - 1);
  await ctx.globalState.update(`pos/${course.id}`, current()!.key);
  update();
  web.sync();
}

async function next() {
  const s = current();
  if (!s) return;
  await setDone(s.key, true);
  await go(pos + 1);
}

async function setDone(key: string, done: boolean) {
  const set = doneSet();
  if (done) set.add(key);
  else set.delete(key);
  await ctx.globalState.update(doneKey(), [...set]);
  update();
  web.sendState();
}

async function resetProgress() {
  if (!course) return;
  const ok = await vscode.window.showWarningMessage(
    `Reset your progress in ${course.title}?`,
    { modal: true },
    'Reset',
  );
  if (ok !== 'Reset') return;
  await ctx.globalState.update(doneKey(), undefined);
  await go(0);
  web.sendState();
}

async function jumpTo() {
  if (!course) return chooseCourse();
  const done = doneSet();
  type Item = vscode.QuickPickItem & { i?: number; choose?: boolean };
  const items: Item[] = [];
  let page = '';
  course.steps.forEach((s, i) => {
    if (s.page !== page) {
      page = s.page;
      items.push({
        label: s.pageTitle,
        kind: vscode.QuickPickItemKind.Separator,
      });
    }
    items.push({
      label: `${done.has(s.key) ? '$(pass-filled)' : '$(circle-large-outline)'} ${s.text}`,
      detail: s.sectionTitle,
      description: i === pos ? 'current' : undefined,
      i,
    });
  });
  items.push(
    { label: '', kind: vscode.QuickPickItemKind.Separator },
    { label: '$(book) Choose another course…', choose: true },
  );

  const qp = vscode.window.createQuickPick<Item>();
  qp.items = items;
  qp.activeItems = items.filter((it) => it.i === pos);
  qp.placeholder = `${course.title}: jump to an instruction`;
  qp.matchOnDetail = true;
  const pick = await new Promise<Item | undefined>((resolve) => {
    qp.onDidAccept(() => resolve(qp.selectedItems[0]));
    qp.onDidHide(() => resolve(undefined));
    qp.show();
  });
  qp.dispose();
  if (pick?.choose) return chooseCourse();
  if (pick?.i !== undefined) return go(pick.i);
}

/** The editor group for files: not the strip's or the web page's, preferably the active one. */
function mainGroup() {
  const groups = vscode.window.tabGroups;
  const others = groups.all.filter((g) => !g.tabs.some((t) => isStrip(t) || web.isWeb(t)));
  return others.includes(groups.activeTabGroup) ? groups.activeTabGroup : others[0];
}

async function openFile(s: Step) {
  const root = vscode.workspace.workspaceFolders?.[0];
  if (!root || !s.file) return;
  const [from, to = from] = String(s.line ?? 1)
    .split('-')
    .map(Number);
  const uri = vscode.Uri.joinPath(root.uri, s.dir, s.file);
  try {
    await vscode.window.showTextDocument(uri, {
      viewColumn: mainGroup()?.viewColumn,
      selection: new vscode.Range(from - 1, 0, to - 1, Number.MAX_SAFE_INTEGER),
    });
  } catch {
    vscode.window.showErrorMessage(`Could not open ${s.dir}/${s.file}`);
  }
}

async function openTerminal(s: Step) {
  await terminal(s.dir, typeof s.terminal === 'string' ? s.terminal : undefined);
}

let starting: { t: vscode.Terminal; ready: Promise<void> } | undefined;

/** Created when the course loads, so shell start-up (prompt, virtualenv activation) is over before the first click. */
async function trainingTerminal(dir: string) {
  let t = vscode.window.terminals.find((t) => t.name === 'Training' && t.exitStatus === undefined);
  if (!t) {
    const root = vscode.workspace.workspaceFolders?.[0];
    const created = vscode.window.createTerminal({ name: 'Training', cwd: root && vscode.Uri.joinPath(root.uri, dir) });
    // Text sent before the first prompt is echoed twice; wait for shell integration (or give up after a few seconds).
    const ready = new Promise<void>((resolve) => {
      const done = () => {
        sub.dispose();
        clearTimeout(timer);
        resolve();
      };
      const sub = vscode.window.onDidChangeTerminalShellIntegration((e) => e.terminal === created && done());
      const timer = setTimeout(done, 3000);
    });
    starting = { t: created, ready };
    t = created;
  }
  if (starting?.t === t) await starting.ready;
  return t;
}

/** Types the command at the prompt; the learner presses Enter. */
async function terminal(dir: string, command?: string) {
  const t = await trainingTerminal(dir);
  t.show();
  // Ctrl-U first clears anything already typed at the prompt, such as the same command from an earlier click.
  if (command) t.sendText(`\x15${command}`, false);
}

function openWeb() {
  web.show((mainGroup()?.viewColumn ?? vscode.ViewColumn.One) + 1);
}

// The strip: a webview alone in a short, locked editor group above the editors.

const isStrip = (t: vscode.Tab) =>
  t.input instanceof vscode.TabInputWebview &&
  (t.input.viewType.endsWith(VIEW_TYPE) || t.input.viewType.endsWith(COURSES_TYPE));

// "Single column layout", "join groups" or a drag can put the strip in a group with files.
async function checkMerged() {
  const groups = vscode.window.tabGroups.all;
  const group = groups.find((g) => g.tabs.some(isStrip));
  if (!panel || !group) return;
  if (group.tabs.some((t) => !isStrip(t))) {
    // The merged group keeps the strip's lock; files could no longer open in it.
    await vscode.commands.executeCommand('workbench.action.focusFirstEditorGroup');
    await vscode.commands.executeCommand('workbench.action.unlockEditorGroup');
    panel.dispose();
    await show();
  } else if (groups.length < 2) {
    await vscode.commands.executeCommand('workbench.action.newGroupBelow');
    await fit();
  }
}

async function rebuild() {
  for (const g of vscode.window.tabGroups.all.filter((g) => g.tabs.some(isStrip))) {
    if (g.tabs.every(isStrip)) await vscode.window.tabGroups.close(g);
    else await vscode.window.tabGroups.close(g.tabs.filter(isStrip));
  }
  await closeEmptyGroups();
  await show();
}

// A locked group isn't closed when its last tab goes, so an old strip leaves an empty group behind.
async function closeEmptyGroups() {
  const groups = vscode.window.tabGroups.all;
  const empty = groups.filter((g) => !g.tabs.length);
  if (empty.length) await vscode.window.tabGroups.close(empty.length === groups.length ? empty.slice(1) : empty);
}

async function show() {
  if (panel) return panel.reveal(panel.viewColumn, true);
  const before = await getLayout();
  await vscode.commands.executeCommand('workbench.action.focusFirstEditorGroup');
  await vscode.commands.executeCommand('workbench.action.newGroupAbove');
  // A pinned tab shows a pin instead of a close button. Pinned tabs keep the order they were pinned in.
  adoptCourses(
    vscode.window.createWebviewPanel(COURSES_TYPE, 'Courses', vscode.ViewColumn.Active, { enableScripts: true }),
  );
  await vscode.commands.executeCommand('workbench.action.pinEditor');
  adopt(vscode.window.createWebviewPanel(VIEW_TYPE, 'Training', vscode.ViewColumn.Active, { enableScripts: true }));
  await vscode.commands.executeCommand('workbench.action.pinEditor');
  await vscode.commands.executeCommand('workbench.action.lockEditorGroup');
  // newGroupAbove only spans the first column. Groups keep their grid order in a new layout, and the strip is now
  // first, so wrapping the old layout below it makes the strip span the window.
  if (before.orientation !== 1)
    await setLayout({
      orientation: 1,
      groups: [{ size: 1 }, { size: 1, groups: before.groups }],
    });
  await fit();
}

const getLayout = () => vscode.commands.executeCommand<any>('vscode.getEditorLayout');
const setLayout = (layout: unknown) => vscode.commands.executeCommand('vscode.setEditorLayout', layout);

// Shrink the strip's group to 1 px above its minimum height, keeping the rest of the layout.
// At exactly the minimum, VS Code treats the strip as minimized and the group below as expanded: activating the
// strip then expands it, and a split of the group below (the web page) takes all of its width.
async function fit() {
  let layout = await getLayout();
  if (layout.orientation !== 1 || layout.groups.length < 2) return;
  const sum = (gs: { size: number }[]) => gs.reduce((n, g) => n + g.size, 0);
  const total = sum(layout.groups);
  const rest = sum(layout.groups.slice(2));
  layout.groups[0].size = 1;
  layout.groups[1].size = total - 1 - rest;
  await setLayout(layout);
  layout = await getLayout();
  const min = layout.groups[0].size;
  layout.groups[0].size = min + 1;
  layout.groups[1].size = total - min - 1 - rest;
  await setLayout(layout);
  await vscode.commands.executeCommand('workbench.action.focusBelowGroup');
}

function adopt(p: vscode.WebviewPanel) {
  panel = p;
  restore.hide();
  p.iconPath = {
    light: vscode.Uri.joinPath(ctx.extensionUri, 'media', 'strip-light.svg'),
    dark: vscode.Uri.joinPath(ctx.extensionUri, 'media', 'strip-dark.svg'),
  };
  p.webview.options = { enableScripts: true };
  p.webview.html = html();
  p.title = view().title;
  // A hidden webview reloads its HTML when shown again, with the state baked in when it was set.
  p.onDidChangeViewState(() => p.visible && update());
  p.onDidDispose(() => {
    panel = undefined;
    coursesPanel?.dispose();
    restore.show();
    setTimeout(closeEmptyGroups, 0);
  });
  p.webview.onDidReceiveMessage((m: { cmd: string }) => {
    const s = current();
    switch (m.cmd) {
      case 'prev':
        return go(pos - 1);
      case 'next':
        return next();
      case 'toggle':
        return s && setDone(s.key, !doneSet().has(s.key));
      case 'jump':
        return jumpTo();
      case 'choose':
        return chooseCourse();
      case 'retry':
        return load();
      case 'web':
        return openWeb();
      case 'file':
        return s && openFile(s);
      case 'terminal':
        return s && openTerminal(s);
      case 'tooTall':
        return fit();
    }
  });
}

function adoptCourses(p: vscode.WebviewPanel) {
  coursesPanel = p;
  p.iconPath = {
    light: vscode.Uri.joinPath(ctx.extensionUri, 'media', 'courses-light.svg'),
    dark: vscode.Uri.joinPath(ctx.extensionUri, 'media', 'courses-dark.svg'),
  };
  p.webview.options = { enableScripts: true };
  p.webview.html = coursesHtml();
  p.title = course?.title ?? 'Courses';
  p.onDidChangeViewState(() => p.visible && updateCourses());
  p.onDidDispose(() => {
    coursesPanel = undefined;
    panel?.dispose();
  });
  p.webview.onDidReceiveMessage(async (m: { cmd: string; page?: string }) => {
    if (m.cmd === 'tooTall') return fit();
    if (m.cmd === 'retry') return load();
    if (m.cmd === 'reset') return resetProgress();
    if (m.cmd === 'chapter' && course) {
      const done = doneSet();
      const first = course.steps.findIndex((st) => st.page === m.page && !done.has(st.key));
      await go(first >= 0 ? first : course.steps.findIndex((st) => st.page === m.page));
      panel?.reveal(panel.viewColumn, true);
      await vscode.commands.executeCommand('workbench.action.focusBelowGroup');
    }
    if (m.cmd === 'choose') {
      const before = course?.id;
      await chooseCourse();
      if (course?.id !== before) {
        panel?.reveal(panel.viewColumn, true);
        await vscode.commands.executeCommand('workbench.action.focusBelowGroup');
      }
    }
  });
}

function coursesView() {
  const keys = new Set(course?.steps.map((st) => st.key));
  const done = doneSet();
  const chapters: { page: string; title: string; done: number; total: number; current: boolean }[] = [];
  for (const st of course?.steps ?? []) {
    let ch = chapters.at(-1);
    if (ch?.page !== st.page) {
      ch = { page: st.page, title: shortTitle(st.pageTitle), done: 0, total: 0, current: st.page === current()?.page };
      chapters.push(ch);
    }
    ch.total++;
    if (done.has(st.key)) ch.done++;
  }
  return {
    title: course?.title,
    chapters,
    done: [...doneSet()].filter((k) => keys.has(k)).length,
    total: course?.steps.length ?? 0,
    loading: !courses && !error,
    error: !!error,
  };
}

function updateCourses() {
  if (!coursesPanel) return;
  coursesPanel.title = course?.title ?? 'Courses';
  coursesPanel.webview.postMessage(coursesView());
}

function view() {
  const base = {
    title: 'Training',
    crumb: '',
    done: false,
    first: true,
    last: true,
    file: false,
    terminal: false,
  };
  if (error)
    return {
      ...base,
      status: 'error',
      text: `Could not load the training instructions: ${error}`,
    };
  if (!courses)
    return {
      ...base,
      status: 'loading',
      text: 'Loading training instructions…',
    };
  const s = current();
  if (!course || !s)
    return {
      ...base,
      status: 'choose',
      text: 'Choose a training course to start.',
    };
  const crumb = `${shortTitle(s.pageTitle)} › ${s.section || s.sectionTitle} · ${pos + 1}/${course.steps.length}`;
  return {
    status: 'step',
    text: s.text,
    // The tab title carries the breadcrumb; without tabs the strip shows it.
    title: crumb,
    crumb: vscode.workspace.getConfiguration('workbench.editor').get('showTabs') === 'none' ? crumb : '',
    tooltip: `${course.title} › ${s.pageTitle} › ${s.sectionTitle}\nClick to mark as done`,
    done: doneSet().has(s.key),
    first: pos === 0,
    last: pos === course.steps.length - 1,
    file: !!s.file,
    terminal: s.terminal !== undefined,
  };
}

function update() {
  updateCourses();
  if (!panel) return;
  const v = view();
  panel.title = v.title;
  panel.webview.postMessage(v);
}

const SNAP_BACK = `
  // Snap back if a sash drag or "reset group sizes" made the strip tall.
  let t;
  const check = () => {
    clearTimeout(t);
    t = setTimeout(() => { if (innerHeight > 100) vscode.postMessage({ cmd: 'tooTall' }); }, 500);
  };
  window.addEventListener('resize', check);
  check();`;

function coursesHtml() {
  const nonce = Math.random().toString(36).slice(2);
  return /* html */ `<!DOCTYPE html>
<html><head><meta charset="UTF-8">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; script-src 'nonce-${nonce}';">
<style>
  html, body { height: 100%; margin: 0; padding: 0; overflow: hidden; }
  body {
    display: flex; align-items: center; gap: 6px; padding: 0 8px; box-sizing: border-box;
    background: var(--vscode-editorWidget-background); color: var(--vscode-foreground);
    font: var(--vscode-font-size) var(--vscode-font-family);
    border-bottom: 1px solid var(--vscode-panel-border);
    overflow-x: auto; scrollbar-width: thin;
  }
  .note { color: var(--vscode-descriptionForeground); white-space: nowrap; }
  button {
    border-radius: 2px; padding: 1px 8px; cursor: pointer; white-space: nowrap; flex: none;
    border: 1px solid var(--vscode-widget-border, transparent);
    font: inherit; background: var(--vscode-button-secondaryBackground); color: var(--vscode-button-secondaryForeground);
  }
  button:hover { background: var(--vscode-button-secondaryHoverBackground); }
  .title { font-weight: 600; white-space: nowrap; }
  .spacer { flex: 1; }
  .chapter { display: flex; gap: 6px; align-items: baseline; background: none; }
  .chapter[aria-current] { border-color: var(--vscode-focusBorder); background: var(--vscode-button-secondaryBackground); }
  .count { color: var(--vscode-descriptionForeground); font-size: 0.9em; }
  .count.complete { color: #0dc09d; }
  button.primary { background: var(--vscode-button-background); color: var(--vscode-button-foreground); border-color: var(--vscode-button-border, transparent); }
  button:focus-visible { outline: 1px solid var(--vscode-focusBorder); }
</style></head>
<body>
<script nonce="${nonce}">
  const vscode = acquireVsCodeApi();
  const el = (tag, props) => Object.assign(document.createElement(tag), props);
  const button = (text, cmd, primary) => {
    const b = el('button', { textContent: text, className: primary ? 'primary' : '' });
    b.onclick = () => vscode.postMessage({ cmd });
    return b;
  };
  function render(v) {
    if (v.error) return document.body.replaceChildren(el('span', { className: 'note', textContent: 'Could not load the courses.' }), button('Retry', 'retry'));
    if (v.loading) return document.body.replaceChildren(el('span', { className: 'note', textContent: 'Loading courses…' }));
    if (!v.title) return document.body.replaceChildren(el('span', { className: 'note', textContent: 'No course chosen.' }), button('Choose course', 'choose', true));
    const chapters = v.chapters.map((ch) => {
      const b = el('button', { className: 'chapter', title: ch.title + ': ' + ch.done + ' of ' + ch.total + ' done' });
      if (ch.current) b.setAttribute('aria-current', 'step');
      b.append(ch.title, el('span', { className: 'count' + (ch.done === ch.total ? ' complete' : ''), textContent: ch.done === ch.total ? '\u2713' : ch.done + '/' + ch.total }));
      b.onclick = () => vscode.postMessage({ cmd: 'chapter', page: ch.page });
      return b;
    });
    document.body.replaceChildren(
      el('span', { className: 'title', textContent: v.title }),
      el('span', { className: 'note', textContent: v.done + '/' + v.total }),
      ...chapters,
      el('span', { className: 'spacer' }),
      button('Reset progress', 'reset'),
      button('Change course', 'choose', true),
    );
  }
  render(${JSON.stringify(coursesView()).replace(/</g, '\\u003c')});
  window.addEventListener('message', e => render(e.data));
  ${SNAP_BACK}
</script>
</body></html>`;
}

function html() {
  const nonce = Math.random().toString(36).slice(2);
  return /* html */ `<!DOCTYPE html>
<html><head><meta charset="UTF-8">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; script-src 'nonce-${nonce}';">
<style>
  html, body { height: 100%; margin: 0; padding: 0; overflow: hidden; }
  body {
    display: flex; align-items: center; gap: 6px; padding: 0 8px; box-sizing: border-box;
    background: var(--vscode-editorWidget-background); color: var(--vscode-foreground);
    font: var(--vscode-font-size) var(--vscode-font-family);
    border-bottom: 1px solid var(--vscode-panel-border);
  }
  [hidden] { display: none !important; }
  .label { flex: 1; min-width: 0; display: flex; gap: 8px; align-items: baseline; }
  @media (min-height: 56px) {
    .label { flex-direction: column; gap: 2px; }
    .text { max-width: 100%; }
  }
  .crumb { color: var(--vscode-descriptionForeground); white-space: nowrap; font-size: 0.9em; }
  .text { white-space: nowrap; overflow: hidden; text-overflow: ellipsis; font-weight: 600; font-size: 1.1em; }
  .step .label { cursor: pointer; }
  button {
    border-radius: 2px; padding: 1px 8px; cursor: pointer; white-space: nowrap;
    border: 1px solid var(--vscode-widget-border, transparent);
    font: inherit; background: var(--vscode-button-secondaryBackground); color: var(--vscode-button-secondaryForeground);
  }
  button:hover { background: var(--vscode-button-secondaryHoverBackground); }
  button.primary { background: var(--vscode-button-background); color: var(--vscode-button-foreground); border-color: var(--vscode-button-border, transparent); }
  button.primary:hover { background: var(--vscode-button-hoverBackground); }
  button:focus-visible { outline: 1px solid var(--vscode-focusBorder); }
  button:disabled { opacity: 0.5; cursor: default; }
  #toggle {
    flex: none; width: 16px; height: 16px; padding: 0; margin: 0 4px; display: grid; place-items: center;
    border: 1.5px solid var(--vscode-descriptionForeground); border-radius: 3px; background: none; color: #000;
  }
  #toggle:hover { border-color: #0dc09d; background: none; }
  #toggle svg { width: 14px; height: 14px; visibility: hidden; }
  #toggle.done, #toggle.done:hover { border-color: #0dc09d; background: #0dc09d; }
  #toggle.done svg { visibility: visible; }
</style></head>
<body>
  <button id="prev" class="primary nav" title="Previous instruction" aria-label="Previous instruction">&#9664;</button>
  <button id="next" class="primary nav" title="Done, next instruction" aria-label="Done, next instruction">&#9654;</button>
  <button id="toggle" class="nav" role="checkbox"><svg viewBox="0 0 24 24" aria-hidden="true"><path fill="currentColor" d="M18.71 7.21a1 1 0 0 0-1.42 0l-7.45 7.46l-3.13-3.14A1 1 0 1 0 5.29 13l3.84 3.84a1 1 0 0 0 1.42 0l8.16-8.16a1 1 0 0 0 0-1.47"/></svg></button>
  <div class="label" id="label" role="button" tabindex="0"><span class="crumb" id="crumb"></span><span class="text" id="text"></span></div>
  <button data-cmd="jump" id="jump" title="Jump to another instruction">Jump to…</button>
  <button data-cmd="file" id="file" title="Open the file for this instruction">Open file</button>
  <button data-cmd="terminal" id="terminal" title="Open the training terminal">Terminal</button>
  <button data-cmd="web" id="web" title="Show this instruction on the training website">Web page</button>
  <button data-cmd="choose" id="choose" class="primary">Choose course</button>
  <button data-cmd="retry" id="retry">Retry</button>
<script nonce="${nonce}">
  const vscode = acquireVsCodeApi();
  const $ = id => document.getElementById(id);
  function render(v) {
    const step = v.status === 'step';
    document.body.className = v.status;
    $('crumb').textContent = v.crumb;
    $('crumb').hidden = !v.crumb;
    $('text').textContent = v.text;
    $('label').title = v.tooltip || v.text;
    $('toggle').classList.toggle('done', v.done);
    $('toggle').setAttribute('aria-checked', v.done);
    $('toggle').title = v.done ? 'Done (click to undo)' : 'Mark as done';
    for (const b of document.querySelectorAll('.nav, #web, #jump')) b.hidden = !step;
    $('prev').disabled = v.first;
    // Next on the last instruction still marks it done.
    $('next').disabled = v.last && v.done;
    $('file').hidden = !v.file;
    $('terminal').hidden = !v.terminal;
    $('choose').hidden = v.status !== 'choose';
    $('retry').hidden = v.status !== 'error';
  }
  render(${JSON.stringify(view()).replace(/</g, '\\u003c')});
  window.addEventListener('message', e => render(e.data));
  const send = cmd => () => vscode.postMessage({ cmd });
  $('prev').onclick = send('prev');
  $('next').onclick = send('next');
  $('toggle').onclick = send('toggle');
  $('label').onclick = () => document.body.className === 'step' && vscode.postMessage({ cmd: 'toggle' });
  $('label').onkeydown = e => (e.key === 'Enter' || e.key === ' ') && $('label').onclick();
  for (const b of document.querySelectorAll('[data-cmd]')) b.onclick = send(b.dataset.cmd);
  ${SNAP_BACK}
</script>
</body></html>`;
}
