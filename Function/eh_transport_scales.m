function scales=eh_transport_scales(Q,V)
%EH_TRANSPORT_SCALES Fixed prior/static trajectory characteristic scales.
if iscell(Q),Q=Q{1};end
q=max(diag(Q),0);v=max(diag(V),0);
scales=ones(9,1);scales(1)=Inf;
scales(2:5)=max(sqrt(q(2:5)+[v(4);v(4);0;0]),1);
scales(6:9)=max(sqrt(v),[1e-6;1e-6;1e-6;1]);
end
