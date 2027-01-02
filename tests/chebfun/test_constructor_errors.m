function pass = test_constructor_errors(pref)

if ( nargin == 0 )
    pref = chebfunpref();
end

pass = [];

try
    chebfun(@(x, y) x + y);
catch ME
    % not sure who does/should catch it... as long as someone does!
    pass(end+1) = true;
end

try
    chebfun('x + y');
catch ME
    pass(end+1) = strcmp(ME.identifier,'CHEBFUN:CHEBFUN:str2op:indepvars');
end

try
    chebfun('exp(2 + pi');  % deliberately missing bracket
catch ME
    pass(end+1) = strcmp(ME.identifier,'CHEBFUN:CHEBFUN:str2op:parse');
end

end
