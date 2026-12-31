function [A,x,W] = synthetic(seed,N,M,K,L)
%SYNTHETIC Return dictionary, shared sparse spectrum and complex unit noise.
%   Noise is scaled by the caller to set the expected measurement SNR.
validateattributes(seed,{'numeric'},{'scalar','integer','nonnegative','<',2^32});
validateattributes(N,{'numeric'},{'scalar','integer','>',1});
validateattributes(M,{'numeric'},{'scalar','integer','positive','<=',N});
validateattributes(K,{'numeric'},{'scalar','integer','positive','<=',min(M,N-1)});
validateattributes(L,{'numeric'},{'scalar','integer','positive'});
prev=rng; restore=onCleanup(@()rng(prev)); %#ok<NASGU>
rng(seed,'twister');
A=randn(M,N); A=A./sqrt(sum(abs(A).^2,1));
x=zeros(N,1); x(randperm(N,K))=exp(2i*pi*rand(K,1));
W=(randn(M,L)+1i*randn(M,L))/sqrt(2);
end
