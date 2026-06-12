function smooth = run_rts_smoother(filt)
A = filt.model.A;
T = numel(filt.m_filt);
nz = filt.model.nz;

m_s = cell(T,1); P_s = cell(T,1);

m_s{T} = filt.m_filt{T};
P_s{T} = filt.P_filt{T};

for k = T-1:-1:1
    Pf = filt.P_filt{k};
    Pp_next = filt.P_pred{k+1};

    % smoother gain
    G = (Pf*A') / Pp_next;

    m_s{k} = filt.m_filt{k} + G*(m_s{k+1} - filt.m_pred{k+1});
    P_s{k} = Pf + G*(P_s{k+1} - Pp_next)*G';
    P_s{k} = (P_s{k}+P_s{k}')/2;
end

smooth = struct();
smooth.m_smooth = m_s;
smooth.P_smooth = P_s;
end
