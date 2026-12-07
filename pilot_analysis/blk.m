function S = blk(m, paras)
% Closed-form replacement for calculateAgentBlockParam (no vpasolve).
% Min-time accelerate/decelerate over one edge of length d with mass m.
% d*a = ln cosh(u) + 0.5 ln(1 + tanh(u)^2), u = w*td ; te = (u + atan(tanh u))/w
persistent cache
if isempty(cache), cache = containers.Map('KeyType','int64','ValueType','any'); end
key = int64(round(m*1e9));
if isKey(cache, key), S = cache(key); return; end
d = paras.d;
a = paras.A/m;
b = sqrt(paras.T^2 - m^2*paras.g^2)/m;
k = sqrt(b/a);
w = sqrt(a*b);
lncosh = @(u) u + log1p(exp(-2*u)) - log(2);
f = @(u) lncosh(u) + 0.5*log(1 + tanh(u).^2) - d*a;
hi = 1; while f(hi) < 0, hi = 2*hi; end
u = fzero(f, [0 hi]);
S.vs = k;
S.vm = k*tanh(u);
S.td = u/w;
S.te = (u + atan(tanh(u)))/w;
S.ec = m*(paras.c0*S.te + paras.c1*d);
cache(key) = S;
end
