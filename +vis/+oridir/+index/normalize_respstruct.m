function [respstruct, hasdirection] = normalize_respstruct(respstruct)
% NORMALIZE_RESPSTRUCT - put a tuning curve's angles in [0, 360) and in order
%
% [RESPSTRUCT, HASDIRECTION] = vis.oridir.index.normalize_respstruct(RESPSTRUCT)
%
% Wraps the angles in RESPSTRUCT.curve(1,:) to [0, 360) (compass degrees)
% and sorts the columns of RESPSTRUCT.curve, and the entries of
% RESPSTRUCT.ind if it is present, by angle, so that each angle keeps its own
% responses. The index and fit functions assume angles in this form; a
% stimulus set such as -157.5:22.5:180 is otherwise misread.
%
% HASDIRECTION is true if the angles span 180 degrees or more of the circle
% (see vis.oridir.index.angular_span), so that the curve samples direction;
% false if they fit within a half circle, so that it samples orientation alone.
%
% It is an error for two angles to be the same after wrapping (e.g. 0 and 360).
%
% See also: vis.oridir.index.angular_span, vis.oridir.index.oridir_vectorindexes,
%   vis.oridir.index.oridir_fitindexes

angles = mod(respstruct.curve(1,:), 360);
[angles, order] = sort(angles);
if numel(unique(angles)) < numel(angles)
	error('vis:oridir:index:normalize_respstruct:DuplicateAngles', ...
		'Two stimulus angles are the same after wrapping to [0, 360): %s.', mat2str(angles));
end;
respstruct.curve = respstruct.curve(:, order);
respstruct.curve(1,:) = angles;
if isfield(respstruct, 'ind')
	respstruct.ind = respstruct.ind(order);
end;
hasdirection = vis.oridir.index.angular_span(angles) >= 180;
