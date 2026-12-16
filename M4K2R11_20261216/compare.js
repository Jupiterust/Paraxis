const fs=require('fs'), vm=require('vm'),html=fs.readFileSync('compare.html','utf8')
let group=[],els={},im,cb
const ctx={createImageData:(w,h)=>({data:new Uint8ClampedArray(w*h*4)}),putImageData:i=>im=i}
for (const m of html.matchAll(/id=(\w+)/g))els[m[1]]={classList:{toggle(){}},dataset:{},clientWidth:720,clientHeight:460,appendChild:x=>group.push(x),getContext:()=>ctx}
const document={getElementById:k=>els[k],createElement:()=>({classList:{toggle(){}}}),querySelectorAll:()=>group}
vm.runInNewContext(html.split('<script>')[1].split('</script>')[0],{document,window:{},devicePixelRatio:1,requestAnimationFrame:f=>cb=f})
for(let k of ['s','r','h','l','split','hit','first']){els[k].onclick();cb();fs.writeFileSync('../plates12'+k+'.rgba',im.data)}