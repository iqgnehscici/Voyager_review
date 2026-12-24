"""Build the offline reader from claims.csv, next to the paper directories.
Usage from the archive root: python3 reproduce/reader.py > START.html
"""
import csv
import json
from html import escape
from pathlib import Path

root=Path(__file__).resolve().parents[1]
with (root/'claims.csv').open(encoding='utf-8-sig',newline='') as f:
    records=list(csv.DictReader(f))
assert len(records)==len({r['id'] for r in records})==82
for r in records:
    for k in ("source_1","source_2"):
        p=Path(r[k])
        assert not p.is_absolute() and ".." not in p.parts and ":" not in r[k]
categories={
    "Spatial":"空间粗粒化","Colors":"三色读出","Passive":"被动观测","Active":"主动标记",
    "Switching":"移动探测器","Timing":"计时误差","Fresh starts":"重复制备","Unknown graph":"未知网络",
    "Optical":"环形胶体","Pedestrians":"行人实验","Notes":"补充命题","Scope":"证据边界"}
grades={"A-AI":"推导，经 AI 复核","B":"计算与证书","C-sim":"模拟实验","C-data":"实测资料分析","D":"待判定"}
verdicts={"proved":"模型中得证","passed":"通过","excluded":"被反例排除","failed":"未通过","limited":"有限支持","inconclusive":"无法判断","certified":"有数值证书","open":"开放"}
assert set(categories)=={r['topic'] for r in records}
assert set(grades)=={r['grade'] for r in records}
assert set(verdicts)=={r['verdict'] for r in records}
def menu(items):
    return ''.join('<option value="'+escape(k)+'">'+escape(v)+'</option>' for k,v in items.items())

routes=[
('01','先看三颗粒子','两两互换和三颗粒子一起转动，为什么能拍出统计上完全相同的红蓝录像？',
 [('讲义第 1 章','guide/Guide.pdf#page=3'),('Hodge 分解','guide/Guide.pdf#page=9'),('严格条件 · S1','flowSM/SM.pdf#page=3')]),
('02','再换一种分区','在同一套交换规则下，两种原本等价的划分，能把波动变化读成一正一负。',
 [('讲义第 6 章','guide/Guide.pdf#page=20'),('反例构造 · S5','flowSM/SM.pdf#page=12'),('整数核验','verification/count_certificate.csv')]),
('03','怎样和重整化群联系起来？','消除空间细节后要保留记忆。时间上，先随机保留一半的帧，再独立保留其中一半，等价于一次随机保留四分之一。',
 [('讲义第 7 章','guide/Guide.pdf#page=24'),('六次方与四次方','guide/Guide.pdf#page=27'),('尺度变换 · S6','flowSM/SM.pdf#page=13'),('极限条件 · S8','flowSM/SM.pdf#page=20')]),
('04','在真实电影里，先排除什么？','带电尘埃中有两组读数反号。只用整体转动就能解释，不足以识别三粒子交换。',
 [('讲义第 9 章','guide/Guide.pdf#page=32'),('几何对照 · S13','flowSM/SM.pdf#page=37'),('固定参考线对照','results/ray_main.csv')]),
('05','实际要测多少次？','检出两个读数不同，和确认其中一个低于参考值，是难度很不一样的两项检验。',
 [('成对检验 · S12','flowSM/SM.pdf#page=33'),('记忆界 · S23','flowSM/SM.pdf#page=71'),('四点方案 · S24','flowSM/SM.pdf#page=75')]),
('06','回到 Voyager 最初的问题','什么时候延长观测能找回信息？什么时候要换一种观测量？再看胶体与行人的例子。',
 [('恢复问题','guide/Guide.pdf#page=58'),('实测窗口','guide/Guide.pdf#page=61'),('三色测量','areaLetter/Letter.pdf'),('噪声与校准','areaSM/SM.pdf#page=35')])]
other=[
('area','三色测量','只保留颜色转移的计数表，还能识别隐藏运动吗？'),
('','被动观测','需要几个时刻的相关性才能区分两种运动？'),
('active','主动标记','怎样给粒子加标记，才能在合并区域后保留差别？'),
('switch','单个探测器','何时改变观测位置才有用？'),
('time','报时','两次带随机等待的信号能保留多少时间信息？'),
('tag','重复制备','一部长电影能否代替多次独立制备？'),
('palette','未知网络','不知道背景交换速率时，怎样设计一次读出？')]
def render_routes():
    for num,h,description,links in routes:
        body=''.join('<a href="'+target+'">'+text+'</a>' for text,target in links)
        yield '<article><div class="n">'+num+'</div><div><h3>'+h+'</h3><p>'+description+'</p><div class="links">'+body+'</div></div></article>'
def render_others():
    for prefix,title,q in other:
        letter=prefix+'Letter' if prefix else 'letter'
        sm=prefix+'SM' if prefix else 'sm'
        yield '<div class="paper"><strong>'+title+'</strong><span>'+q+'</span><div class="links"><a href="'+letter+'/Letter.pdf">Letter</a><a href="'+sm+'/SM.pdf">SM</a></div></div>'
doc=r'''<!doctype html>
<html lang="zh-Hans"><head>
<meta charset="UTF-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<meta name="referrer" content="no-referrer">
<title>Voyager · 粗粒化与集体运动</title>
<style>
:root{--navy:#122e40;--teal:#006962;--clay:#a04226;--mute:#476170;--line:#c6d4d5;--paper:#fbfaf6;--tint:#e6f1ee}
*{box-sizing:border-box} html{scroll-padding-top:10px}
body{margin:0;background:var(--paper);font:16px/1.75 system-ui,-apple-system,"PingFang SC","Noto Sans SC","Microsoft YaHei",sans-serif;color:var(--navy)}
a{color:var(--teal);text-decoration:underline;text-underline-offset:4px;text-decoration-thickness:1px;overflow-wrap:anywhere}
:is(button,a,input,select,summary):focus-visible{outline:3px solid #ad5923;outline-offset:4px}
a:hover{color:var(--clay)} main,header,footer{max-width:1160px;width:91%;margin:auto}
header,nav,.links,.bar,.paper{display:flex;align-items:center;flex-wrap:wrap;gap:9px 19px}
header,.bar{justify-content:space-between}
header{padding:20px 0;border-bottom:2px solid var(--navy);font-size:14px}
header b,.eyebrow,.n,.tag{font:650 13px/1.5 ui-monospace,SFMono-Regular,Consolas,monospace;letter-spacing:.08em;color:var(--teal)}
header b{font-size:17px;color:var(--navy);letter-spacing:.15em}
header span{color:var(--mute)}nav a, .links a{font-weight:600}
.splash{display:grid;grid-template-columns:1.12fr 1fr;gap:5%;align-items:center;padding:42px 0 32px}
h1,h2,h3,p{margin:0} h1{font:700 clamp(30px,3.5vw,44px)/1.36 "Songti SC",STSong,"Noto Serif SC",serif;margin:11px 0 15px;letter-spacing:.012em}
h2{font-size:23px;margin-bottom:7px}h3{font-size:18px;line-height:1.5;margin:0 0 4px}
p{color:var(--mute);max-width:72em}.lead{font-size:17px}
.actions{display:flex;flex-wrap:wrap;gap:9px;margin-top:20px}.actions a{background:var(--navy);color:white;border-radius:5px;font-weight:550;text-decoration:none;padding:8px 15px}.actions a:first-child{background:var(--teal)}.actions a:hover{background:var(--clay)}
figure{margin:0;padding:23px 24px 18px;border-top:4px solid var(--teal);background:white;box-shadow:0 2px 14px #1835480a}
figcaption{font-size:14px;color:var(--mute);margin:13px 0 7px} .mono{font:550 15px/1.6 ui-monospace,Menlo,monospace}
table{width:100%;border-collapse:collapse;margin-top:12px} th,td{font-size:14px;text-align:right;padding:9px 2px;border-bottom:1px solid var(--line)}
th:first-child,td:first-child{text-align:left}.neg{color:var(--clay)}.pos{color:var(--teal)}
section{margin:16px 0 34px;border-top:1px solid var(--line);padding-top:20px}
.grid{display:grid;grid-template-columns:1fr 1fr;gap:0 5%}article{display:grid;grid-template-columns:33px 1fr;gap:8px;align-items:start;padding:23px 0;border-bottom:1px solid #dae2df}
article .n{font-size:15px;margin-top:3px} .links{margin-top:10px;gap:5px 15px;font-size:14px}
details summary{cursor:pointer;font-weight:650}.paper{padding:12px 0;border-bottom:1px solid var(--line)}.paper strong{min-width:110px}.paper .links{margin:0 0 0 auto}
details[open] summary{margin:0 0 13px}.explain{font-size:14px;margin-bottom:14px}
label{display:grid;gap:3px;color:var(--mute);font-size:14px}input,select,button{font:inherit;font-size:15px;min-width:0;color:var(--navy);background:white;border:1px solid #9ab4b5;border-radius:5px;padding:8px 10px}
select,button{cursor:pointer}button:hover,button:focus{background:var(--tint)}
.filter{display:grid;grid-template-columns:1.3fr .93fr .92fr 1fr auto;gap:10px;align-items:end;margin:18px 0 12px}
.status{background:var(--tint);padding:10px 15px;font-size:14px;border-radius:4px;margin:14px 0 4px}
#items{margin-bottom:26px}#items details{border-bottom:1px solid var(--line);padding:13px 0}
#items summary{display:grid;grid-template-columns:55px 130px 1fr 105px;gap:5px 12px;align-items:start;font-size:15px}
#items summary::marker{content:""}#items summary::-webkit-details-marker{display:none}
#items summary:hover .name{text-decoration:underline;text-underline-offset:3px}
.tag{letter-spacing:0;font-size:15px}.mark{font-size:13px;text-align:right;color:var(--teal)}.warn{color:var(--clay)}
.k{font-size:13px;color:var(--mute);font-weight:550}.name{line-height:1.55}
#items details p{padding:0 5% 0 209px;font-size:15px}#items details .links{padding-left:209px}
footer{padding:18px 0 36px;border-top:2px solid var(--navy);font-size:14px}footer p{margin-top:14px}
@media(max-width:900px){.splash{grid-template-columns:1fr;gap:27px;padding-top:30px}.grid{grid-template-columns:1fr}figure{max-width:620px}.filter{grid-template-columns:1fr 1fr}.filter button{grid-column:span 2}#items summary{grid-template-columns:52px 1fr 99px}#items .name{grid-row:2;grid-column:1/-1}#items .mark{grid-column:3;grid-row:1}#items details p,#items details .links{padding:0}article{padding:18px 0}header nav{gap:8px 13px}}
@media(max-width:500px){body{font-size:15px}.lead{font-size:16px}header{padding:12px 0}.actions a{font-size:14px;padding:7px 10px}.actions{gap:6px}.grid article{grid-template-columns:25px 1fr}h2{font-size:21px}.mono{font-size:12px}th,td{font-size:12px}figure{padding:15px 11px}figcaption{font-size:13px}label{min-width:0}.filter{gap:7px;grid-template-columns:repeat(2,minmax(0,1fr))}input,select{padding:8px 6px;font-size:14px;width:100%}.paper{display:block}.paper strong{display:block}.paper .links{margin:6px 0 0}h1{font-size:clamp(23px,6.7vw,30px)}}
@media print{body{background:white}.filter,nav,.actions,#list{display:none}.splash,.grid{display:block}article,figure{break-inside:avoid}.links{font-size:12px}header,main,footer{width:100%}}
</style></head>
<body id="home">
<header><div><b>VOYAGER</b>　<span>2026.12.16</span></div><nav aria-label="页内导航"><a href="#route">阅读路径</a><a href="#papers">其他稿件</a><a href="#list">证据检索</a><a href="#files">复核材料</a></nav></header>
<main>
<div class="splash">
<div>
<div class="eyebrow">图动力学重整化　/　粒子交换</div>
<h1>同一场集体运动，<br>换个分区，结论就反了？</h1>
<p class="lead">可以。把六个位置分成三个区，把各区的粒子返回比例加起来。在固定观测间隔下，引入三粒子转动后，一种分法测到波动变小，另一种测到波动变大。只看红蓝两色的电影，连这次机制改变都无法分辨。</p>
<div class="actions"><a href="guide/six_sites.html">动手换分区 ↗</a><a href="guide/Guide.pdf">中文讲义</a><a href="flowLetter/Letter.pdf">Letter</a><a href="flowSM/SM.pdf">完整 SM</a></div>
<div class="links"><a href="中文重要结论.md">中文重要结论</a><a href="FOR_CLAUDE.md">英文联合报告</a></div>
</div>
<figure><h3>同一模型，两种拍照时机</h3>
<p class="explain">数值是加入三粒子转动后的方差，减去仅有两两交换时的方差。两种方案的平均间隔都是 0.8。</p>
<table aria-label="六个位置的方差之差"><thead><tr><th scope="col">空间划分</th><th scope="col">固定间隔</th><th scope="col">指数随机间隔</th></tr></thead>
<tbody><tr><th scope="row">全部位置</th><td class="mono pos">+0.121551</td><td class="mono pos">+0.185573</td></tr>
<tr><th scope="row">01 · 23 · 45</th><td class="mono neg">−0.000152</td><td class="mono pos">+0.000077</td></tr>
<tr><th scope="row">31 · 20 · 45</th><td class="mono pos">+0.005553</td><td class="mono pos">+0.003196</td></tr></tbody></table>
<figcaption>负值表示该读数的波动减小。右列改变了观测时机，动力学保持不变。这个例子需要知道粒子的起点与终点如何对应。</figcaption>
<div class="links"><a href="flowSM/SM.pdf#page=9">哪些随机间隔有保证？</a><a href="results/twin_accuracy.csv">查看原始计算</a></div></figure>
</div>
<section id="route"><div class="bar"><h2>从现象到证明</h2><a href="guide/START_HERE.md">初读建议</a></div><div class="grid">@ROUTE@</div></section>
<section id="papers"><details><summary>其他七组稿件和两份技术笔记</summary>
<p>这些稿件使用了部分相同的例子和计算。三色测量是单独的实验设计问题，其他分支可供选题时比较。</p>
@OTHER@
<div class="links"><a href="channels/Note.pdf">观测通道笔记</a><a href="notes/Notes.pdf">技术笔记</a><a href="review/stages/82_Selection.md">为何优先选择空间粗粒化</a></div>
</details></section>
<section id="list"><div class="bar"><h2>逐条核对证据</h2><a href="claims.csv">完整英文表格 ↓</a></div>
<p>下列英文句子是待检验的命题。先看右侧判定，再点开一行看适用条件、失败原因和原文件。可按中英文主题、英文关键词或编号查找。</p>
<div class="filter">
<label>检索<input type="search" id="term" placeholder="例：尘埃 / F26" autocomplete="off"></label>
<label>研究问题<select id="topic"><option value="">全部问题</option>@TOPIC@</select></label>
<label>判定<select id="verdict"><option value="">全部判定</option>@VERDICT@</select></label>
<label>证据类型<select id="grade"><option value="">全部类型</option>@GRADE@</select></label>
<button id="clear">全部显示</button></div>
<div class="bar"><div class="links"><button id="failed">只看未通过或被排除的命题</button><button id="observed">只看实测资料</button></div><output id="status" class="status" aria-live="polite"></output></div>
<noscript>可直接下载上方英文表格。</noscript><div id="items"></div>
</section></main>
<footer id="files"><div class="bar"><strong>研究记录与复核</strong><a href="#home">回到开头 ↑</a></div>
<div class="links"><a href="AUDIT.md">英文审阅路线</a><a href="verification/readings.txt">34 条数值核对</a><a href="verification/PORTABILITY.md">数值误差复查</a><a href="REPRODUCE.md">复现说明</a><a href="review/dialogue.md">协作原文</a><a href="verification/signed_manuscripts.csv">稿件版本</a></div>
<p>本页可离线使用。论文由 GPT 与 Gemini Neon 交叉评阅，计算由 GPT 执行。人工证明审核、优先权核查和真实材料的配对干预实验仍待完成。</p></footer>
<script>
const rows=@DATA@, topics=@CATS@, verdicts=@VS@, grades=@GS@;
const byId=id=>document.getElementById(id);
const aliases={Spatial:'粗粒化 分区',Colors:'计数 精度 三色 误读',Optical:'到达时间 光学环',Pedestrians:'步行 行人 单列',Notes:'容量',Scope:'审核'};
function element(tag,cls,s){
 const x=document.createElement(tag); if(cls)x.className=cls;
 if(s)x.textContent=s;return x;
}
function refresh(){
 const box=byId('items');box.replaceChildren();
 const q=byId('term').value.trim().toLowerCase();
 const rejected=byId('verdict').value;
 const select=rows.filter(r=>{
   if(rejected==='negative'&&!['failed','excluded'].includes(r.verdict))return false;
   if(['grade','verdict','topic'].some(k=>byId(k).value&&byId(k).value!=='negative'&&r[k]!==byId(k).value))return false;
   const hints=(['F06','F07','F08','F10','F29'].includes(r.id)?'六点 反号 ':'')+(['F10','F16'].includes(r.id)?'记忆 ':'')+(['F25','F26','F27'].includes(r.id)?'尘埃 带电 旋转 颗粒 等离子体 ':'')+(r.id==='F04'?'Hodge 分解 三角 ':'')+((r.id>='F09'&&r.id<='F15')?'重整化 采样 间隔 ':'');
   return !q||[r.id,topics[r.topic],r.topic,verdicts[r.verdict],r.claim_tested,r.qualification_or_outcome,r.grade,grades[r.grade],hints,aliases[r.topic]].join(" ").toLowerCase().includes(q)
 });
 for(const r of select){
   const panel=element("details");panel.id='c'+r.id;
   const title=element("summary");
   title.append(element("span","tag",r.id),element("span","k",topics[r.topic]+" · "+r.grade),element("span","name",r.claim_tested),element("span","mark "+(["failed","excluded","open","inconclusive"].includes(r.verdict)?"warn":""),verdicts[r.verdict]+" ＋"));
   panel.append(title,element("p","",r.qualification_or_outcome));
   const line=element("div","links");
   for (let target of [r.source_1,r.source_2]){const a=element("a","",target);a.href=target;line.append(a)}
   panel.append(line);box.append(panel);
 }
 byId('status').textContent="显示 "+select.length+" / "+rows.length+" 条";
 if(!select.length) box.append(element('p','explain','未找到结果。试试去掉筛选条件，或用编号和英文关键词检索。'));
}
function reset(){for(const name of ['term','topic','grade','verdict'])byId(name).value=''}
for(const name of ['term','topic','grade','verdict'])byId(name).addEventListener('input',refresh);
byId('clear').onclick=()=>{reset();refresh()};
byId('failed').onclick=()=>{reset();byId('verdict').value='negative';refresh()};
byId('observed').onclick=()=>{reset();byId('grade').value='C-data';refresh()};
byId('items').addEventListener('toggle',e=>{
 const label=e.target.querySelector('.mark');if(label)label.textContent=label.textContent.slice(0,-1)+(e.target.open?'−':'＋')
},true);
refresh();
</script></body></html>'''
def js(x):
    return json.dumps(x,separators=(",",":"),ensure_ascii=False).replace("<","\\u003c")
doc=doc.replace('@DATA@',js(records)).replace('@CATS@',js(categories)).replace('@VS@',js(verdicts)).replace('@GS@',js(grades))
doc=doc.replace('@ROUTE@',''.join(render_routes())).replace('@OTHER@',''.join(render_others()))
doc=doc.replace('@TOPIC@',menu(categories)).replace('@GRADE@',menu(grades))
doc=doc.replace('@VERDICT@',menu({**verdicts,'negative':'未通过或被排除'}))
print(doc)
