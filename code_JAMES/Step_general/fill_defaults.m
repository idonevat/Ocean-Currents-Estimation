function s = fill_defaults(s, d)
% Fill missing fields in struct s from defaults struct d.
if nargin < 1 || isempty(s), s = struct(); end
f = fieldnames(d);
for i=1:numel(f)
    if ~isfield(s, f{i}) || isempty(s.(f{i}))
        s.(f{i}) = d.(f{i});
    end
end
end
