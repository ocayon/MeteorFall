function r = rand(varargin)
% Harness override of rand(): when the global REF_RAND holds a sequence,
% scalar calls rand() return its values in order, so that the Python port
% can be fed the identical sequence. Otherwise it defers to the builtin.

global REF_RAND REF_RAND_POS

if nargin > 0 || isempty(REF_RAND)
    r = builtin('rand', varargin{:});
    return
end
REF_RAND_POS = REF_RAND_POS + 1;
r = REF_RAND(REF_RAND_POS);
end
