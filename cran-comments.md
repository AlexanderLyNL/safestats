## Test environments
* local macOS 15.8.3 M1 install, R 4.5.2
* devtools::check()
* R-Hub v2 via Github Actions:
  - linux (R-devel)
  - windows (R-devel)
  - macos (R-devel)
* Manual uploads on win-builder.r-project.org
  - R-oldrelease
  - R-release
  - R-devel

## R CMD check results
There were no ERRORs, no WARNINGs, or NOTEs. 

## Downstream dependencies
* revdepcheck::revdep_check(num_workers = 4)
No problems found. 
