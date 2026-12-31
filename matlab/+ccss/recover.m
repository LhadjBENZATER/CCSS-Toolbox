function out = recover(A,Y,K,method,bk,a)
%RECOVER Solve a common-dictionary MMV problem with known sparsity.
%   r = ccss.recover(A,Y,K,'MRMP'); or ccss.recover(A,Y,K,'SOMP')
%   r.X and r.support are raw results. r.mask is a top-K report.
%   Receiver averaging is explicit: pass ccss.vds(Y) as the second input.
if nargin < 5, bk = 0.65; end
if nargin < 6, a = 0.7; end
validateattributes(A,{'numeric'},{'2d','nonempty','finite'});
validateattributes(Y,{'numeric'},{'2d','nonempty','finite','nrows',size(A,1)});
A=double(A); Y=double(Y);
[M,N]=size(A);
validateattributes(K,{'numeric'},{'scalar','integer','positive','<=',min(M,N-1)});
assert(all(abs(sqrt(sum(abs(A).^2,1))-1)<=1.1e-7),'ccss:norm','Use unit-norm columns.');
K=double(K);
switch upper(char(method))
    case 'MRMP'
        validateattributes(bk,{'numeric'},{'scalar','real','positive','<=',1});
        validateattributes(a,{'numeric'},{'scalar','real','positive','<',1});
        X=ccss.reference.fct_MRMP(A,A',Y,K,bk,a);
    case 'SOMP'
        X=zeros(N,size(Y,2)); R=Y; S=[];
        for t=1:K
            if norm(R,'fro')<1e-10, break; end
            score=sum(abs(A'*R).^2,2);
            score(S)=-Inf;
            [peak,j]=max(score);
            if peak<=0, break; end
            S=[S j]; %#ok<AGROW>
            X(S,:)=lsqminnorm(A(:,S),Y);
            R=Y-A(:,S)*X(S,:);
        end
    otherwise
        error('ccss:method','Specify MRMP or SOMP.');
end
out.X=X;
out.support=find(any(X~=0,2));
out.energy=sum(abs(X).^2,2);
[~,idx]=sort(out.energy,'descend');
out.mask=false(N,1);
out.mask(idx(1:K))=true;
end
