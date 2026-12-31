function check_ccss()
%CHECK_CCSS Compare MATLAB with the Python reference outputs on shared data.
root=fileparts(mfilename('fullpath'));
addpath(fullfile(root,'matlab'));
f=load(fullfile(root,'fixtures','shared.mat'));
assert(norm(ccss.vds(f.Y)-f.Yv,'fro')<1e-11);
f.K=double(f.K);
methods={'mrmp','somp'}; variants={'raw','vds'}; data={f.Y,f.Yv};
for i=1:2
    for j=1:2
        stem=[methods{i} '_' variants{j}];
        actual=ccss.recover(f.A,data{j},f.K,methods{i});
        assert(norm(actual.X-f.(stem),'fro')<1e-8, ['Coefficient mismatch: ' stem]);
        assert(isequal(actual.mask,logical(f.([stem '_mask']))),['Mask mismatch: ' stem]);
        if i==1
            ref=ccss.reference.fct_MRMP(f.A,f.A',data{j},f.K,0.65,0.7);
            assert(norm(ref-actual.X,'fro')<1e-12);
        end
    end
end
A=eye(8); X=zeros(8,2); X(3,:)=1i; X(6,:)=2;
for i=1:2
    out=ccss.recover(A,X,2,methods{i});
    s=ccss.metrics(any(X~=0,2),out.mask);
    assert(s.f1==1 && s.pf==0 && s.exact);
end
demo=demo_ccss_toolbox(false,2);
assert(isequal(size(demo.trialF1),[2,6,4,2]));
disp('CCSS MATLAB checks passed.')
end
