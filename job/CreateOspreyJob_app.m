function app = CreateOspreyJob_app(varargin)
%% app = CreateOspreyJob_app(varargin)
%   Deprecated. The App Designer job builder has been replaced by the
%   programmatic app CreateOspreyJob (Osprey 3.0). This wrapper is kept
%   for backward compatibility and simply opens CreateOspreyJob.
%
%   See also CreateOspreyJob.

a = CreateOspreyJob(varargin{:});
if nargout > 0
    app = a;
end
end
