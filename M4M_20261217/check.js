const fs=require('fs'), vm=require('vm'),html=fs.readFileSync('M01.html','utf8')
let group=[],els={},im,cb
const ctx={createImageData:(w,h)=>({data:new Uint8ClampedArray(w*h*4)}),putImageData:i=>im=i}
for (const m of html.matchAll(/id=(\w+)/g))els[m[1]]={classList:{toggle(){}},dataset:{},clientWidth:560,clientHeight:510,appendChild:x=>group.push(x),getContext:()=>ctx}
const document={getElementById:k=>els[k],createElement:()=>({classList:{toggle(){}}}),querySelectorAll:()=>group}
vm.runInNewContext(html.split('<script>')[1].split('</script>')[0],{document,window:{},atob:s=>Buffer.from(s,"base64").toString("binary"),devicePixelRatio:1,requestAnimationFrame:f=>cb=f})

let target=Buffer.alloc(3*840*765*4);
for(let [j,k] of ['all','Wheel_450','Q1_K012','tire','cap','foot'].entries()){
if(k.includes('_')){els.pose.value=k;els.pose.onchange()}else els[k].onclick();cb()
let frame=Buffer.from(im.data);console.log(k,els.title.textContent,frame.filter((x,i)=>i%4===3&&x>0).length)
if(j<3)for(let i=0;i<765;i++)frame.copy(target,(i*3+j)*840*4,i*840*4,(i+1)*840*4)}
fs.writeFileSync('result.rgba',target)