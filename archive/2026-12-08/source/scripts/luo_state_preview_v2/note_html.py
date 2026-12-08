"""Render this report's restricted Markdown without installing dependencies."""
import html,re
def inline(s):
 s=html.escape(s)
 s=re.sub(r'\*\*(.+?)\*\*',r'<strong>\1</strong>',s)
 return re.sub(r'\[([^\]]+)\]\((https://[^)]+)\)',r'<a href="\2">\1</a>',s)
def render_note(text):
 out=[];table=False
 for line in text.splitlines():
  if line.startswith('|'):
   if set(line.replace('|','').replace('-','').replace(':','').strip())==set():continue
   if not table:out.append('<div class="scroll"><table>');table=True
   out.append('<tr>'+''.join('<td>'+inline(c.strip())+'</td>' for c in line.strip('|').split('|'))+'</tr>')
   continue
  if table:out.append('</table></div>');table=False
  if line.startswith('# '):continue
  if line.startswith('## '):out.append('<h3>'+inline(line[3:])+'</h3>')
  elif line:out.append('<p>'+inline(line)+'</p>')
 if table:out.append('</table></div>')
 return ''.join(out)
