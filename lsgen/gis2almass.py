# -*- coding: cp1252 -*-
""" Functions to support the conversion of GIS data export into the ALMaSS input format """
""" 23b13 : addition of Attrib1 with non-NaN values wrt to TOVs, for use in BatPest project for TOLEs 56, 503, 504, 505 """
""" 23c15 : farm_ids = df_fields.FARM_ID.unique() --> farm_ids = df_polyref[df_polyref['FarmRef_global']>=0].FarmRef_global.unique() to overcome "Farmref without any fields" issue
            + increased sync to the Ela's DE gis2almass.py which the <farm_ids => change noted above is taken from
            N.B. following the form in the DE gis2almass, def make_polyref_df and def make_farms_df have switched position order """

import pandas as pd

def Trace( function_name,  *argv ):
    function_name = function_name + '():\t'
    #print("GIS2ALMaSS: ", function_name, *argv)

# Build the Polyref dataframe with global farm ids, this is changed to local farm ids after make_farms_df() is processed
# Table Header: <PolyType> <PolyRefNum> <Area> <FarmRef> <UnsprayedMarginRef=-1> <SoilType> <Openness=-1> <CentroidX=-1> <CentroidY=-1> <Elevation[float]> <Slope[float]> <Aspect[float]> <PollenNectarCurve[int]>
# N.B. ATTR LINK column holds TOLE values (reclassified by Part 2); field polygons are identified by
# ATTR FARM_ID >= 0 (written by Part 2 using fieldsLookup gridcode->FARM_ID mapping).
def make_polyref_df(df_attr, df_fields, df_soil, withAttrib1=0, pn_lookup=None):
    trace_function_name = "make_polyref_df"

    # Start making the polyref dataframe
    df_polyref = df_attr.copy()

    # LINK already holds the TOLE value for every polygon (reclassified by Part 2)
    df_polyref = df_polyref.rename(columns={"LINK": "PolyType"})

    # FarmRef_global: read directly from ATTR FARM_ID column if available, else -1
    if 'FARM_ID' in df_polyref.columns:
        df_polyref['FarmRef_global'] = pd.to_numeric(df_polyref['FARM_ID'], errors='coerce').fillna(-1).astype(int)
    else:
        df_polyref['FarmRef_global'] = -1

    # Put the soil column onto the polyref
    df_polyref['SoilType'] = df_polyref['Value'].map(df_soil.set_index('Value')['MAJORITY'])
    df_polyref['SoilType'] = df_polyref['SoilType'].fillna(-1)
    df_polyref['SoilType'] = df_polyref['SoilType'].astype(int)
    no_soil = df_polyref[ df_polyref.SoilType.isnull() == False ]
    Trace(trace_function_name, ' Soil Check (should be True): ', ( len(no_soil) == len(df_soil) ))

    # Put Elevation columns (zero for now)
    df_polyref['Elevation'] = 0
    df_polyref['Slope'] = 0
    df_polyref['Aspect'] = 0

    # Put PollenNectarCurve here (default -1, mapped from lookup table if provided)
    df_polyref['PollenNectarCurve'] = -1

    # Not calculated here, but in ALMaSS
    df_polyref['UnsprayedMarginRef'] = -1
    df_polyref['Openness'] = -1
    df_polyref['CentroidX'] = -1
    df_polyref['CentroidY'] = -1

    # Attrib1: default T00; set from TOV column in ATTR for fruit/bush-fruit field polygons
    df_polyref['Attrib1'] = 'T00'
    df_polyref['Attrib1'] = df_polyref['Attrib1'].astype(object)

    if 'TOV' in df_polyref.columns:
        tov = df_polyref['TOV']
        df_polyref['Attrib1'].mask(tov.isin(['tov_DKOrchApple',  'tov_DKOOrchApple']),  'T01', inplace=True)
        df_polyref['Attrib1'].mask(tov.isin(['tov_DKOrchCherry', 'tov_DKOOrchCherry']), 'T02', inplace=True)
        df_polyref['Attrib1'].mask(tov.isin(['tov_DKOrchPear',   'tov_DKOOrchPear']),   'T03', inplace=True)
        df_polyref['Attrib1'].mask(tov.isin(['tov_DKOrchOther',  'tov_DKOOrchOther']),  'T04', inplace=True)
        df_polyref['Attrib1'].mask(tov.isin(['tov_DKBushFruit_Perm1']),                  'T01', inplace=True)
        df_polyref['Attrib1'].mask(tov.isin(['tov_DKOBushFruit_Perm1']),                 'T02', inplace=True)
        df_polyref['Attrib1'].mask(tov.isin(['tov_DKBushFruit_Perm2']),                  'T01', inplace=True)
        df_polyref['Attrib1'].mask(tov.isin(['tov_DKOBushFruit_Perm2']),                 'T02', inplace=True)

    Trace(trace_function_name, f' Fields with FarmRef_global >= 0: {(df_polyref["FarmRef_global"] >= 0).sum()}')

    df_polyref_done = df_polyref.rename(columns={"Value": "PolyRefNum", "Count": "Area"})

    # Replace FarmRef NaN with -1 (no owner in ALMaSS is -1)
    df_polyref_done['FarmRef_global'] = df_polyref_done['FarmRef_global'].fillna(-1).astype(int)

    # Apply pollen/nectar curve mapping if lookup table provided
    if pn_lookup is not None:
        Trace(trace_function_name, ' Applying pollen/nectar curve mapping from lookup table')
        pn_dict = dict(zip(pn_lookup['TOLE'], pn_lookup['Pollen/nectar curve no']))
        df_polyref_done['PollenNectarCurve'] = df_polyref_done['PolyType'].map(pn_dict).fillna(-1).astype(int)
        Trace(trace_function_name, f' Mapped {(df_polyref_done["PollenNectarCurve"] != -1).sum()} polygons to PN curves')

    polyref_done_column_order = ['PolyType', 'PolyRefNum', 'Area', 'FarmRef', 'UnsprayedMarginRef', 'SoilType', 'Openness', 'CentroidX','CentroidY', 'Elevation', 'Slope', 'Aspect', 'PollenNectarCurve' ]
    #polyref_done_column_order = ['PolyType', 'PolyRefNum', 'Area', 'FarmRef', 'UnsprayedMarginRef', 'SoilType', 'Openness', 'CentroidX','CentroidY', 'Elevation', 'Slope', 'Aspect', 'PollenNectarCurve', 'Attrib1']

    return df_polyref_done, polyref_done_column_order # == df_polyref, polyref_columnorder in main


# Build the FarmRef dataframe
# Table Header: <FARMID> <FARMTYPENUMBER> [ ToDo: <FARMTYPESTRING> ]
def make_farms_df(df_polyref, df_fields):
    trace_function_name = "make_farms_df"

    # Build farm list directly from FIELDS (ATTR LINK values are TOLE codes, not field gridcodes,
    # so df_polyref['FarmRef_global'] is not populated; FIELDS is the authoritative source).
    farm_ids = sorted(df_fields['FARM_ID'].unique())
    farm_ids = [f for f in farm_ids if f >= 0]

    df_farms = pd.DataFrame({'Global_Farm_ID': farm_ids})
    df_farms['FARM_ID_LOCAL'] = df_farms.index
    df_new_farm_numbers = df_farms.copy()

    Trace(trace_function_name, 'df_new_farm_numbers = \n', df_new_farm_numbers)

    # Get FarmType per global FARM_ID from FIELDS
    farm_type_map = df_fields.groupby('FARM_ID')['FARMTYPE'].first()
    df_farms['FarmType'] = df_farms['Global_Farm_ID'].map(farm_type_map)

    df_farms = df_farms.drop(columns=['Global_Farm_ID'])

    # Create one nominal farm for fields with FARM_ID == -1 (no CVR registration).
    has_no_cvr_fields = (df_fields['FARM_ID'] == -1).any()
    if has_no_cvr_fields:
        prevalent_type = int(df_farms['FarmType'].mode().iloc[0]) if len(df_farms) > 0 else 2
        nominal_local_id = len(df_farms)
        nominal_global_id = -1
        df_farms = pd.concat([
            df_farms,
            pd.DataFrame([{'FARM_ID_LOCAL': nominal_local_id, 'FarmType': prevalent_type}])
        ], ignore_index=True)
        df_new_farm_numbers = pd.concat([
            df_new_farm_numbers,
            pd.DataFrame([{'Global_Farm_ID': nominal_global_id, 'FARM_ID_LOCAL': nominal_local_id}])
        ], ignore_index=True)
        Trace(trace_function_name, f'Nominal farm created: local_id={nominal_local_id}, FarmType={prevalent_type}')

    # ALMaSS expects farm-type codes in the FarmRef file to start from 32 (the
    # internal ALMaSS farm-type enum offset), whereas the classifier emits
    # 0-based types (0=ConvPig ... 16=OtherFarmTypes). Recode here, at the point
    # the FarmRef is produced, so all upstream data stays 0-based for indexing.
    ALMASS_FARMTYPE_OFFSET = 32
    df_farms['FarmType'] = (
        pd.to_numeric(df_farms['FarmType'], errors='coerce').fillna(-1).astype(int)
        + ALMASS_FARMTYPE_OFFSET
    )

    return df_new_farm_numbers, df_farms

