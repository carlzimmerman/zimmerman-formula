# G9H1 departures from FROZEN_CRITERIA.md (ff06e7db24), append-only

- **C1 (compute note, coordinator's update).** Free disk was 165 GB (decimal) at 15:18 UTC, probably a staged macOS
  update, not a lane. The disk floor is 157 GB free (not 170), and F/work/ stays under 0.5 GB (not 1 GB). Checked
  before each heavy step; below 157 GB the lane pauses and reports. F/work/ is not git-ignored in this repository, so
  this lane writes no work/ folder at all; every output is small and committed by explicit path.
