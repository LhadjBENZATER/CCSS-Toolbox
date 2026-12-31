function Yv = vds(Y)
%VDS Leave-one-out averaging of receiver columns in an M-by-L matrix.
%   Channels must share a dictionary. This transform mixes receiver noise.
validateattributes(Y, {'numeric'}, {'2d','nonempty','finite'});
L = size(Y,2);
assert(L >= 2, 'ccss:channels','VDS needs two or more receivers.');
Yv = double(Y) * ((ones(L)-eye(L))/(L-1));
end
