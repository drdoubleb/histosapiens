// Parse once into arithmetic on positional arguments. The token limit bounds
// nesting and evaluation cost. No input is interpreted as JavaScript.
function compileExpression(text,names=[]){
  if(text.length>160)throw Error('Keep the formula to 160 characters or fewer.');
  const tokens=text.match(/(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?|[a-zA-Z_]\w*|\S/g)||[];
  if(tokens.length>64)throw Error('Simplify the formula to 64 terms and symbols or fewer.');
  if(!tokens.length)throw Error('Enter a formula.');
  const functions=new Map([
    ['abs',Math.abs],['sqrt',Math.sqrt],['sin',Math.sin],['cos',Math.cos],
    ['min',Math.min],['max',Math.max]
  ]);
  const operators=new Map([
    ['+',[1,(a,b)=>a+b]],['-',[1,(a,b)=>a-b]],
    ['*',[2,(a,b)=>a*b]],['/',[2,(a,b)=>a/b]],['^',[3,(a,b)=>a**b]]
  ]);
  let pos=0;
  function finite(n){
    if(!Number.isFinite(n))throw Error('Expected a finite number. Check for division by zero, overflow or a negative square root.');
    return n
  }
  function expect(symbol){
    if(tokens[pos++]!==symbol)throw Error('Expected “'+symbol+'”.')
  }
  function operand(){
    const t=tokens[pos++];
    if(!t)throw Error('The formula needs another number or variable.');
    if(t==='('){
      const inside=expression();
      expect(')');
      return inside
    }
    if(t==='+'||t==='-'){
      const arg=expression(3); // A leading minus applies after exponentiation.
      return t==='-'?values=>-arg(values):arg
    }
    if(/^(\d|\.\d)/.test(t)){
      const n=finite(Number(t));
      return ()=>n
    }
    if(!/^\w/.test(t))throw Error('Expected a number, variable or function.');
    const index=names.indexOf(t);
    if(index!==-1)return values=>finite(values[index]);
    const fn=functions.get(t);
    if(!fn)throw Error('Unknown name “'+t+'”.');
    expect('(');
    const first=expression();
    if(t==='min'||t==='max'){
      expect(',');
      const second=expression();
      expect(')');
      return values=>fn(first(values),second(values))
    }
    expect(')');
    return values=>finite(fn(first(values)))
  }
  function expression(level=1){
    let result=operand();
    while(operators.has(tokens[pos])){
      const symbol=tokens[pos],[priority,op]=operators.get(symbol);
      if(priority<level)break;
      pos++;
      // Powers group right to left. Equal precedence otherwise groups left to right.
      const left=result,right=expression(symbol==='^'?priority:priority+1);
      result=values=>finite(op(left(values),right(values)))
    }
    return result
  }
  const evaluate=expression();
  if(pos!==tokens.length)throw Error('Expected an operator. Use * for multiplication.');
  return (...values)=>evaluate(values)
}
if(typeof module!=='undefined')module.exports=compileExpression;
