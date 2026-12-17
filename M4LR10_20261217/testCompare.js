const fs=require('fs'),vm=require("vm")
let doc=fs.readFileSync('compare.html','utf8'),js=doc.split('<script>')[1].split('</script>')[0]
let labels=[],canvas={beginPath(){},arc(){},fill(){},moveTo(){},lineTo(){},stroke(){},fillText(t,x,y){if((''+t).includes('MPa'))labels.push([t,x,y])}}
let el={q:{getContext:()=>canvas},r:{getContext:()=>canvas},temp:{value:-40},t:{},tab:{}}
vm.runInNewContext(js,{document:{getElementById:k=>el[k]}})
console.log(labels,el.tab.innerHTML)
for (let i=-60;i<=10;i++){el.temp.value=i;el.temp.oninput();if(!el.tab.innerHTML.includes('416 / 416')||el.tab.innerHTML.includes('NaN'))throw Error(i)}
if(!el.tab.innerHTML.includes('416 / 416'))throw Error()
console.log('71 settings executed')
