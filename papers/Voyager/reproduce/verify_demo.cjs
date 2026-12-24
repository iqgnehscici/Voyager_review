// Offline browser math test. Pass output from six_sites.py --grid as argv[2].
// Only runs the numerical functions from our own distribution, without a DOM.
const fs=require("node:fs"),path=require("node:path"),vm=require("node:vm");
const source=fs.readFileSync(path.join(__dirname,"../guide/six_sites.html"),"utf8");
const code=source.split('<script id="compute">')[1].split('</script>')[0];
const ctx=vm.createContext({});
vm.runInContext(code,ctx);
const rows=fs.readFileSync(process.argv[2],"utf8").trim().split(/\r?\n/).slice(1);
let err=0, range=[[0,0],[0,0]],invert=0;
for(const row of rows){
 const [extra,strength,delay,timing,P,Q,fine]=row.split(",");
 const v=ctx.evaluate(ctx.modes(0,+extra),ctx.modes(+strength,+extra),+delay,timing==="exponential");
 for(let i=0;i<3;i++)err=Math.max(err,Math.abs(v[i]-[+P,+Q,+fine][i]));
}
for(let edge of [false,true]) {
 const ref=ctx.modes(0,edge);
 for(let j=0;j<=100;j++){
   const alt=ctx.modes(j/100,edge);
   for(let i=0;i<=200;i++)for(let h=0;h<=1;h++){
     const v=ctx.evaluate(ref,alt,i/100,h);
     if(v[1]<0 || (h&&v[0]<0) || v[2]<0 || !v.every(Number.isFinite))invert++;
     for(let k=0;k<2;k++){
       let x=v[k]*(k===0?1e4:1e3);
       range[k]=[Math.min(range[k][0],x),Math.max(range[k][1],x)];
     }
   }
 }
}
console.log(JSON.stringify({comparisons:rows.length*3,max_absolute_error:err,chart_ranges:range,unexpected_signs:invert},null,2));
if(rows.length!==100 || !(err<1e-11) || invert || range[0][0]<-2.7 || range[0][1]>4.9 || range[1][1]>7.3)process.exitCode=1;
