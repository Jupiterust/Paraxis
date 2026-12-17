const fs=require('fs'), vm=require('vm'),html=fs.readFileSync('L15D.html','utf8')
let group=[],els={},im,cb
const ctx={createImageData:(w,h)=>({data:new Uint8ClampedArray(w*h*4)}),putImageData:i=>im=i}
for (const m of html.matchAll(/id=(\w+)/g))els[m[1]]={classList:{toggle(){}},dataset:{},clientWidth:900,clientHeight:550,appendChild:x=>group.push(x),getContext:()=>ctx}
const document={getElementById:k=>els[k],createElement:()=>({classList:{toggle(){}}}),querySelectorAll:()=>group}
vm.runInNewContext(html.split('<script>')[1].split('</script>')[0],{document,window:{},atob:s=>Buffer.from(s,"base64").toString("binary"),devicePixelRatio:1,requestAnimationFrame:f=>cb=f})

for(let k of ['whole','frame','drive','side','joint','core','arm','slide','nut','cap','a','b','it']){els[k].onclick();cb();console.log(k,im.data.length,els.mass.textContent);fs.writeFileSync('D15'+k+'.rgba',im.data)}