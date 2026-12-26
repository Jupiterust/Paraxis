const fs=require('fs'),vm=require('vm'),assert=require('assert'),doc={},buttons=[];
const document={getElementById:id=>doc[id]??={append:b=>buttons.push(b)},createElement:()=>({})};
const html=fs.readFileSync('Integration13.html','utf8'),js=html.split('<script>')[1].split('</script>')[0];
vm.runInNewContext(js+";globalThis.items=rows;globalThis.choose=select",globalThis.ctx={document});
assert.equal(buttons.length,4);buttons.forEach(b=>b.onclick());assert.equal(ctx.items.length,344)
for(const r of ctx.items){
 ctx.choose(r.k,r.m+'_'+r.step,'all_50');
 for(const n of ['drop','pressure','force','scores']){assert(!/NaN|undefined|Infinity/.test(doc[n].innerHTML));assert(doc[n].innerHTML.length>80)}
}
console.log('344 curves sets and 4 presets OK');
