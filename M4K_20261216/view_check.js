const fs=require('fs'), vm=require('vm'),html=fs.readFileSync('K01.html','utf8')
let group=[],els={},im,cb
const ctx={createImageData:(w,h)=>({data:new Uint8ClampedArray(w*h*4)}),putImageData:i=>im=i}
for (const m of html.matchAll(/id=(\w+)/g))els[m[1]]={classList:{toggle(){}},dataset:{},clientWidth:720,clientHeight:460,appendChild:x=>group.push(x),getContext:()=>ctx}
const document={getElementById:k=>els[k],createElement:()=>({classList:{toggle(){}}}),querySelectorAll:()=>group}
vm.runInNewContext(html.split('<script>')[1].split('</script>')[0],{document,window:{},devicePixelRatio:1,requestAnimationFrame:f=>cb=f})
const v='C';for(const k of ['A','B','C'])for(const zoom of ['full','roots','jointc','split','lock','wheel','cup','motor','side','shaft','out']){
 els[k].onclick();els[zoom].onclick();cb()
 let pixels=0;for(let i=3;i<im.data.length;i+=4)if(im.data[i])pixels++
 if(pixels<1200||!(parseInt(els.num.textContent)>0))throw Error(v+k+zoom)
 if(v=='C'&&k==(process.argv[3]||'B')&&zoom==(process.argv[4]||'full')&&process.argv[2])fs.writeFileSync(process.argv[2],im.data)
}
console.log('33 renders OK')

for (const id of ['slide','K11','S11','pK11','pS11','tK11','tS11','ang']){
 if(!html.includes('id='+id+' ')&&!html.includes('id='+id+'>')&&!html.includes('id="'+id+'"'))throw Error(id)
 els[id]={setAttribute(k,v){this[k]=v}}
}
vm.runInNewContext(html.split('<script>')[2].split('</script>')[0],{document})
for(const a of [0,.04,1.4,2.5]){
 els.slide.value=a;els.slide.oninput()
 if(+(els.K11.cx)!==+(els.S11.cx)||Math.abs(els.S11.cx-7*Math.tan(a*Math.PI/180))>1e-7)throw Error(a)
 console.log(a,els.tS11.textContent)
}

