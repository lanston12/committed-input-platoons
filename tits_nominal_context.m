function pr=tits_nominal_context(pr)
% Future physical coefficients are nominal and leader acceleration is held.
pr.tc(:)=1; pr.heat(:)=1; pr.cool(:)=1; pr.amb(:)=37.5;
pr.bias(:)=0; pr.amp(:)=0; pr.phase(:)=0;
end
