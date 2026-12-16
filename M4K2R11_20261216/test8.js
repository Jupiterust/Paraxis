const fs=require('fs'), vm=require('vm'),html=fs.readFileSync('K12R.html','utf8')
let group=[],els={},im,cb
const ctx={createImageData:(w,h)=>({data:new Uint8ClampedArray(w*h*4)}),putImageData:i=>im=i}
for (const m of html.matchAll(/id=(\w+)/g))els[m[1]]={classList:{toggle(){}},dataset:{},clientWidth:720,clientHeight:460,appendChild:x=>group.push(x),getContext:()=>ctx}
const document={getElementById:k=>els[k],createElement:()=>({classList:{toggle(){}}}),querySelectorAll:()=>group}
vm.runInNewContext(html.split('<script>')[1].split('</script>')[0],{document,window:{},devicePixelRatio:1,requestAnimationFrame:f=>cb=f})
for(const k of ["V0L", "V0R", "V1L", "V1R", "V2L", "V2R", "V3L", "V3R", "V4L", "V4R", "V5L", "V5R", "V6L", "V6R", "V7L", "V7R", "V8L", "V8R", "V9L", "V9R", "V10L", "V10R"])for(const zoom of ['roots','full','side']){
els[k].onclick();els[zoom].onclick();cb();let pixels=0;for(let i=3;i<im.data.length;i+=4)if(im.data[i])pixels++;
if(pixels<1200||!(parseInt(els.num.textContent)>0))throw Error(k+zoom)
if(k=='V0L'&&zoom=='roots'){fs.writeFileSync('../k12r.rgba',im.data);for(let i of [0,1,2,3,12,13,15,16])group[i].onclick();cb();fs.writeFileSync('../k12ropen.rgba',im.data)}}
console.log('66 renders OK')