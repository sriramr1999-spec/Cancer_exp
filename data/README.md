# NSS data (not included)

The NSS unit-level files cannot be redistributed. Download them free of charge after registering at <https://microdata.gov.in>:

1. **NSS 75th round, Schedule 25.0: Household Social Consumption: Health (2017-18)** – catalogue 152. Unzip to a folder named `CSV_HSCH_75`. The notebooks use the level files whose names contain `R75250L01`, `R75250L02`, `R75250L03`, `R75250L05`, `R75250L06` and `R75250L07`.
2. **NSS 80th round: Household Social Consumption: Health (January–December 2025)** – catalogue 290. Unzip to a folder named `CSV_data_household_social_consumption_heaith_Jan_Dec25`. The notebooks use the files whose names contain `hhscsL1`, `hhscsL2` and `hhscsL4`.

Put both folders in your `Downloads` folder, or point the notebooks to them with the environment variables `NSS_R75` and `NSS_R80`.

Do not commit these files to the repository; `.gitignore` excludes them.
