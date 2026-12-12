function cc_pr(fd, varargin)
%CC_PR  fprintf to the screen and to the open file fd.
fprintf(1, varargin{:}); fprintf(fd, varargin{:});
end
