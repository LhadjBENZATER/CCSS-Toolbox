function s = metrics(truth,mask)
%METRICS Compute binwise detection, false-positive rate, F1 and exact match.
validateattributes(truth,{'logical'},{'column','nonempty'});
validateattributes(mask,{'logical'},{'size',size(truth)});
assert(any(truth) && ~all(truth),'ccss:truth','Both classes are needed.');
s.tp=nnz(mask & truth); s.fp=nnz(mask & ~truth); s.fn=nnz(~mask & truth);
s.pd=s.tp/nnz(truth); s.pf=s.fp/nnz(~truth);
s.f1=2*s.tp/(2*s.tp+s.fp+s.fn); s.exact=isequal(truth,mask);
end
