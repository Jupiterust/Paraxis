// Save one direct CAD viewer frame for the review.
const fs=require("fs"),z=require("zlib"),input=fs.readFileSync(process.argv[2]),w=2520,h=765
if(input.length!=w*h*4)throw Error(input.length)
function be(n){const x=Buffer.alloc(4);x.writeUInt32BE(n>>>0);return x}
function chunk(name,b){const t=Buffer.concat([Buffer.from(name),b]);let c=-1;for(let v of t){c^=v;for(let j=0;j<8;j++)c=(c>>>1)^((c&1)?0xedb88320:0)}return Buffer.concat([be(b.length),t,be(~c)])}
const b=Buffer.alloc((1+3*w)*h)
for(let i=0;i<h;i++)for(let j=0;j<w;j++){
 const x=(i*w+j)*4,y=(3*w+1)*i+1+3*j
 b[y]=input[x+3]?input[x]:243;b[y+1]=input[x+3]?input[x+1]:247;b[y+2]=input[x+3]?input[x+2]:249
}
fs.writeFileSync(process.argv[3]||"preview.png",Buffer.concat([Buffer.from('89504e470d0a1a0a','hex'),chunk('IHDR',Buffer.concat([be(w),be(h),Buffer.from([8,2,0,0,0])])),chunk('IDAT',z.deflateSync(b)),chunk('IEND',Buffer.alloc(0))]))
