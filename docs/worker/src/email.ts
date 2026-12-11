// The sign-in email.

export const LINK_MINUTES = 15;

const esc = (s: string) =>
  s.replace(/[&<>"']/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' })[c]!);

export function signInEmail(link: string, email: string) {
  const subject = 'Your sign-in link for Nextflow Training';
  const text = [
    'Sign in to Nextflow Training',
    '',
    `Open this link to sign in as ${email}:`,
    link,
    '',
    `The link works once and expires in ${LINK_MINUTES} minutes.`,
    'If you did not ask for this email, ignore it. Nobody can sign in without the link.',
    '',
    'Nextflow Training · https://training.nextflow.io',
  ].join('\n');
  // Mirrors the sign-in page's card in the light theme (src/pages/[...lang]/sign-in.astro), in HTML that
  // email clients keep: inline styles, tables, colours as bgcolor attributes as well as CSS (some clients drop
  // CSS backgrounds), the button's colour on its cell, and no background images (so no hero grid).
  // System fonts only: the site's web fonts aren't installed on readers' machines.
  const sans = "font-family:-apple-system,BlinkMacSystemFont,'Segoe UI',Roboto,Helvetica,Arial,sans-serif;";
  const html = `<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="color-scheme" content="light">
<meta name="supported-color-schemes" content="light">
<title>${esc(subject)}</title>
</head>
<body bgcolor="#e2f7f3" style="margin:0;padding:0;background-color:#e2f7f3;">
<div style="display:none;max-height:0;max-width:0;overflow:hidden;opacity:0;font-size:1px;line-height:1px;color:#e2f7f3;mso-hide:all;">Sign in as ${esc(email)}. The link expires in ${LINK_MINUTES} minutes.</div>
<table role="presentation" width="100%" cellpadding="0" cellspacing="0" border="0" bgcolor="#e2f7f3" style="background-color:#e2f7f3;">
<tr><td align="center" style="padding:48px 16px;">
<table role="presentation" width="100%" cellpadding="0" cellspacing="0" border="0" bgcolor="#ffffff" style="max-width:460px;background-color:#ffffff;border:1px solid #d9d8dc;border-radius:8px;">
<tr><td align="center" bgcolor="#ffffff" style="padding:36px 32px 0;text-align:center;background-color:#ffffff;border-radius:8px 8px 0 0;${sans}">
<h1 style="margin:0 0 12px;${sans}font-size:28px;font-weight:600;line-height:1.15;color:#160f26;">Sign in to Nextflow Training</h1>
<p style="margin:0 0 24px;font-size:17px;line-height:1.55;color:#160f26;">Sign in as <strong>${esc(email)}</strong>.</p>
<table role="presentation" width="100%" cellpadding="0" cellspacing="0" border="0"><tr>
<td align="center" bgcolor="#86e0ce" style="border-radius:6px;background-color:#86e0ce;border:1px solid #0dc09d;">
<a href="${esc(link)}" style="display:block;padding:13px 20px;${sans}font-size:16px;font-weight:600;line-height:20px;color:#160f26;text-align:center;text-decoration:none;border-radius:6px;">Sign in</a>
</td></tr></table>
<p style="margin:20px 0 0;font-size:14px;line-height:1.5;color:#5c5767;">The link works once and expires in ${LINK_MINUTES} minutes.<br>If the button does not work, copy this link into your browser:</p>
<p style="margin:8px 0 0;font-size:13px;line-height:1.5;word-break:break-all;"><a href="${esc(link)}" style="color:#087f68;">${esc(link)}</a></p>
</td></tr>
<tr><td style="padding:24px 32px 0;"><table role="presentation" width="100%" cellpadding="0" cellspacing="0" border="0"><tr><td height="1" bgcolor="#dddede" style="height:1px;font-size:0;line-height:0;background-color:#dddede;">&nbsp;</td></tr></table></td></tr>
<tr><td align="center" bgcolor="#ffffff" style="padding:20px 32px 36px;text-align:center;background-color:#ffffff;border-radius:0 0 8px 8px;${sans}">
<p style="margin:0;font-size:14px;line-height:1.5;color:#5c5767;">If you did not ask for this email, ignore it.<br>Nobody can sign in without the link.</p>
</td></tr>
</table>
<p style="margin:20px 0 0;${sans}font-size:13px;color:#5c5767;"><a href="https://training.nextflow.io" style="color:#087f68;">training.nextflow.io</a></p>
</td></tr>
</table>
</body>
</html>`;
  return { subject, text, html };
}
