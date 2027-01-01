; Add CoMover (including its subdirectories) and IDL Astronomy Library
; to !PATH, then run test_companion_rv. The bounds allow Monte Carlo noise.
pro test_companion_rv
  pair = {host_ra:190.88751d0, host_dec:60.014355d0, $
    host_pmra:-126.40d0, host_pmdec:-64.14d0, host_epmra:0.01d0, host_epmdec:0.02d0, $
    host_rv:-10.2d0, host_erv:0.2d0, host_plx:22.24d0, host_eplx:0.01d0, $
    companion_ra:190.8838648d0, companion_dec:60.0239567d0, $
    companion_pmra:-133d0, companion_pmdec:-55d0, $
    companion_epmra:8d0, companion_epmdec:8d0, $
    companion_plx:1d3/44d0, companion_eplx:1d3/44d0^2*4d0}

  common_pm_banyan, pair, missing, mass_host=1d0
  if ~finite(missing.ya_prob) or (missing.ya_prob lt 0.999d0) then $
    message, 'Unexpected result without companion RV tags'

  pair = create_struct(pair, 'COMPANION_RV', -10.2d0, 'COMPANION_ERV', 0.2d0)
  common_pm_banyan, pair, matching, mass_host=1d0
  if ~finite(matching.ya_prob) or (matching.ya_prob le missing.ya_prob) then $
    message, 'Consistent RV should strengthen the comoving hypothesis'

  ; Zero is a real measurement, distinct from an unknown RV.
  pair.companion_rv = 0d0
  common_pm_banyan, pair, zero, mass_host=1d0
  if ~finite(zero.ya_prob) or (zero.ya_prob gt 1d-5) then $
    message, 'Zero RV should be inconsistent with this host'
  if ~finite(zero.star_a.uvw_sep) or (zero.star_a.uvw_sep lt 10d0) then $
    message, 'UVW separation should use measured companion RV'
  if ~finite(zero.star_a.rv_opt) or (abs(zero.star_a.rv_opt) gt 1d0) then $
    message, 'Optimal RV should reflect the precise RV measurement'

  pair.companion_rv = 20d0
  common_pm_banyan, pair, discrepant, mass_host=1d0
  if ~finite(discrepant.ya_prob) or (discrepant.ya_prob gt 1d-50) then $
    message, 'Discrepant companion RV should strongly favor the field'

  pair.companion_erv = 25d0
  common_pm_banyan, pair, uncertain, mass_host=1d0
  if ~finite(uncertain.ya_prob) or (uncertain.ya_prob lt 0.99d0) then $
    message, 'Large RV uncertainty should weaken the RV constraint'
  print, 'Companion RV tests passed'
end
