function v_axis = compute_v_axis_from_clicked(clicked_file)
%COMPUTE_V_AXIS_FROM_CLICKED Compute cylinder-axis vanishing point from clicked points.
%
% Input:
%   clicked_file : .mat file path (expected to contain variable 'pts')
%
% Output:
%   v_axis : 3x1 vanishing point in homogeneous image coordinates (normalized so v_axis(3)=1)
%
% Expected clicked points (inside pts):
%   The scripts assume pts rows include four points c,d,e,f (here: rows 3..6)
%   that define two image lines (c-e) and (d-f) which are parallel in 3D along
%   the cylinder axis direction. Their intersection is the vanishing point.
    S = load(clicked_file);
    if ~isfield(S,'pts')
        error('Expected variable ''pts'' inside %s', clicked_file);
    end
    pts = S.pts;
    c = [pts(3,1); pts(3,2); 1];
    d = [pts(4,1); pts(4,2); 1];
    e = [pts(5,1); pts(5,2); 1];
    f = [pts(6,1); pts(6,2); 1];

    lce = cross(c, e);
    ldf = cross(d, f);
    v_axis = cross(lce, ldf);
    if abs(v_axis(3)) < 1e-9
        error('v_axis unstable (v_axis(3)≈0). Check clicked points c,d,e,f.');
    end
    v_axis = v_axis / v_axis(3);
end

