// ***********************************************************************
// * License and Disclaimer                                              *
// *                                                                     *
// * Copyright 2016 Simone Riggi																			   *
// *																																	   *
// * This file is part of Caesar. 																		   *
// * Caesar is free software: you can redistribute it and/or modify it   *
// * under the terms of the GNU General Public License as published by   *
// * the Free Software Foundation, either * version 3 of the License,    *
// * or (at your option) any later version.                              *
// * Caesar is distributed in the hope that it will be useful, but 			 *
// * WITHOUT ANY WARRANTY; without even the implied warranty of          * 
// * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.                *
// * See the GNU General Public License for more details. You should     * 
// * have received a copy of the GNU General Public License along with   * 
// * Caesar. If not, see http://www.gnu.org/licenses/.                   *
// ***********************************************************************
/**
* @file SourceSelector.cc
* @class SourceSelector
* @brief SourceSelector class
*
* Class to select sources using quality cuts provided in a cut file
* @author S. Riggi
* @date 21/06/2019
*/

#include <SourceSelector.h>
#include <Source.h>
#include <Contour.h>
#include <Cut.h>
#include <CutParser.h>
#include <CodeUtils.h>
#include <AstroUtils.h>
#include <WCSUtils.h>
#include <Consts.h>

#ifdef LOGGING_ENABLED
	#include <Logger.h>
#endif

#include <TObject.h>
#include <TEllipse.h>

#include <iomanip>
#include <iostream>
#include <fstream>
#include <stdio.h>
#include <string>
#include <stdexcept>
#include <algorithm>
#include <math.h>
#include <time.h>
#include <ctime>

using namespace std;

ClassImp(Caesar::SourceSelector)

namespace Caesar {

//Initialize cut fcn registry
SourceSelector::CutFcnRegistry SourceSelector::m_cutFcnRegistry = 
{ 
	{"nPixels",NPixelsCut},
	{"nComponents",NComponentsCut},
	{"minBoundingBox",MinBoundingBoxCut},
	{"goodSourceFlag",GoodSourceFlagCut},
	{"circRatio",CircularityRatioCut},
	{"elongation",ElongationCut},
	{"ellipseAreaRatio",EllipseAreaRatioCut},
	{"beamAreaRatio",BeamAreaRatioCut},
	{"sourceMorphology",SourceMorphCut},
	{"sourceness",SourcenessCut},
	{"sourceSimType",SourceSimTypeCut},
	{"isExtended",ExtendedSourceCut},
	{"isCompact",CompactSourceCut},
	{"hasPixelsAtEdge",HasPixelsAtEdgeCut},
	{"hasFit",HasFitCut},	
	{"fitStatus",SourceFitStatusCut},
	{"hasGoodFitChi2",HasGoodFitChi2Cut},
	{"fitQualityFlag",SourceFitQualityFlagCut},
	{"fitFlux",SourceFluxCut},
	{"fitFluxToIslandRatio",SourceFluxToIslandRatioCut},
	{"fitComponentFlux",SourceComponentFluxCut},
	{"fitComponentCentroidInsideIsland",SourceComponentCentroidInsideIslandCut},
	{"fitComponentIsolatedCentroid",SourceComponentCentroidDistanceCut},
	{"fitComponentPeakFluxToMaxRatio",SourceComponentPeakFluxCut},
	{"fitComponentIntToPeakFluxRatio",SourceComponentIntToPeakFluxCut},
	{"fitComponentPeakSignificance",SourceComponentPeakSignificanceCut},
	{"fitComponentPeakSNR",SourceComponentPeakSNRCut},
	{"fitComponentEccentricityRatio",SourceComponentEccentricityRatioCut},
	{"fitComponentEccentricityAbs",SourceComponentEccentricityAbsCut},
	{"fitComponentBeamAreaRatio",SourceComponentBeamAreaRatioCut},
	{"fitComponentMorphology",SourceComponentMorphCut},
	{"fitComponentSourceness",SourceComponentSourcenessCut}
};

SourceSelector::SourceSelector()
{

}

SourceSelector::~SourceSelector()
{

}

int SourceSelector::SelectSources(std::vector<Source*>& sources_sel,const std::vector<Source*>& sources,std::string cutFile,bool requireAllCutsPassed)
{
	//Check args
	sources_sel.clear();
	if(sources.empty()){
		#ifdef LOGGING_ENABLED
			WARN_LOG("Input source collection to be selected is empty, nothing to be done!");
		#endif
		return 0;
	}
	if(cutFile==""){
		#ifdef LOGGING_ENABLED
			ERROR_LOG("Input cut filename is empty string!");
		#endif
		return -1;
	}

	//Read cut file
	#ifdef LOGGING_ENABLED
		INFO_LOG("Reading input cut file "<<cutFile<<" ...");
	#endif
	int status= CutParser::Instance().Parse(cutFile);
	if(status<0){
		#ifdef LOGGING_ENABLED
			ERROR_LOG("Failed to parse input cut file "<<cutFile<<"!");
		#endif
		return -1;
	}

	//## Print parsed cuts
	#ifdef LOGGING_ENABLED
		INFO_LOG("Printing parsed cuts...");
	#endif
	CutParser::Instance().PrintCuts();

	typedef std::map<std::string, Cut*> CutMap;
	CutMap cuts= CutParser::Instance().GetCuts();
	
	//## Initialize cut rejection stats
	long int nSources= 0;
	long int nSources_sel= 0;
	long int nSourceComponents= 0;
	long int nSourceComponents_sel= 0;
	std::map<std::string,long int> nSourcesRejectedPerCut;
	std::map<std::string,long int> nSourceComponentsRejectedPerCut;
	for (CutMap::const_iterator it = cuts.begin(); it!=cuts.end(); it++){
		std::string cutName= it->first;
		nSourcesRejectedPerCut[cutName]= 0;
		nSourceComponentsRejectedPerCut[cutName]= 0;
	}
	
	//## Loop over source collection and apply cuts to each source
	for(size_t i=0;i<sources.size();i++)
	{
		#ifdef LOGGING_ENABLED
			DEBUG_LOG("Processing source no. "<<i+1<<" (name="<<sources[i]->GetName()<<") ...");
		#endif

		//## Process mother source
		Source* aSource= new Source;
		*aSource= *(sources[i]);
		#ifdef LOGGING_ENABLED
			if(i%1000==0) INFO_LOG("Selecting source no. "<<i+1<<"/"<<sources.size()<<" ...");
		#endif
		
		//- Increment source counter before selection		
		nSources++;		
		int nComponents= aSource->GetNFitComponents();
		nSourceComponents+= nComponents;

		//- Apply cuts
		bool passed= true;
		bool onePassed= false;

		for (CutMap::const_iterator it = cuts.begin(); it!=cuts.end(); it++){
			std::string cutName= it->first;
			Cut* cut= it->second;
				
			//int nComponents_before= aSource->GetNFitComponents();
			int nComponents_before= aSource->GetNSelFitComponents();

			passed= ApplyCut(cutName,aSource,cut);
			
			//int nComponents_after= aSource->GetNFitComponents();
			int nComponents_after= aSource->GetNSelFitComponents();
			int nComponents_rejected= nComponents_before-nComponents_after;
			
			if(!passed) {
				#ifdef LOGGING_ENABLED
					DEBUG_LOG("Source "<<aSource->GetName()<<": cut="<<cutName<<" (nComponents(BEFORE)="<<nComponents_before<<", nComponents(AFTER)="<<nComponents_after<<"), passed? "<<passed);
				#endif
				nSourcesRejectedPerCut[cutName]++;
				nSourceComponentsRejectedPerCut[cutName]+= nComponents_before;
				if(requireAllCutsPassed) break;
			}
			else{
				#ifdef LOGGING_ENABLED
					DEBUG_LOG("Source "<<aSource->GetName()<<": cut="<<cutName<<" (nComponents(BEFORE)="<<nComponents_before<<", nComponents(AFTER)="<<nComponents_after<<"), passed? "<<passed);
				#endif
				if(cut->isEnabled()) onePassed= true;
				nSourceComponentsRejectedPerCut[cutName]+= nComponents_rejected; 
				if(!requireAllCutsPassed && cut->isEnabled()) break;
			}

		}//end loop cuts

		if(!requireAllCutsPassed){
			passed= onePassed;
		}

		
		//## Process nested sources
		#ifdef LOGGING_ENABLED
			DEBUG_LOG("Processing nested sources for source "<<i+1<<" (name="<<aSource->GetName()<<") ...");
		#endif

		std::vector<Source*> nestedSources= aSource->GetNestedSources();
		std::vector<Source*> nestedSources_sel;

		for(size_t j=0;j<nestedSources.size();j++)
		{
			#ifdef LOGGING_ENABLED
				DEBUG_LOG("Processing nested source no. "<<j<<" for source "<<i+1<<" (name="<<aSource->GetName()<<") ...");
			#endif
			Source* aNestedSource= new Source;
			*aNestedSource= *(nestedSources[j]);

			//- Increment source counter before selection		
			nSources++;		
			int nComponents_nested= aNestedSource->GetNFitComponents();
			nSourceComponents+= nComponents_nested;
	
			//- Apply cuts
			bool passed_nested= true;
			bool onePassed_nested= false;

			for (CutMap::const_iterator it = cuts.begin(); it!=cuts.end(); it++){
				std::string cutName= it->first;
				Cut* cut= it->second;
			
				//int nComponents_nested_before= aNestedSource->GetNFitComponents();
				int nComponents_nested_before= aNestedSource->GetNSelFitComponents();
	
				passed_nested= ApplyCut(cutName,aNestedSource,cut);

				//int nComponents_nested_after= aNestedSource->GetNFitComponents();
				int nComponents_nested_after= aNestedSource->GetNSelFitComponents();
				int nComponents_nested_rejected= nComponents_nested_before-nComponents_nested_after;
				
				if(!passed_nested) 
				{
					#ifdef LOGGING_ENABLED
						DEBUG_LOG("Source "<<aNestedSource->GetName()<<": cut="<<cutName<<" (nComponents(BEFORE)="<<nComponents_nested_before<<", nComponents(AFTER)="<<nComponents_nested_after<<"), passed? "<<passed_nested);
					#endif
					nSourcesRejectedPerCut[cutName]++;
					nSourceComponentsRejectedPerCut[cutName]+= nComponents_nested_before; 
					if(requireAllCutsPassed) break;
				}
				else{
					if(cut->isEnabled()) onePassed_nested= true;
					nSourceComponentsRejectedPerCut[cutName]+= nComponents_nested_rejected; 
					if(!requireAllCutsPassed && cut->isEnabled()) break;
				}

			}//end loop cuts

			if(!requireAllCutsPassed){
				passed_nested= onePassed_nested;
			}

			//Add nested sources to selected
			if(passed_nested) {
				#ifdef LOGGING_ENABLED
					DEBUG_LOG("Adding nested source no. "<<j<<" for source "<<i+1<<" (name="<<aSource->GetName()<<") to selected collection ...");
				#endif
				nestedSources_sel.push_back(aNestedSource);
			}

		}//end loop nested sources

		//Add selected sources
		if(passed)
		{
			//- Increment source counters for mother source selected
			nSources_sel++;
			//nSourceComponents_sel+= aSource->GetNFitComponents();
			nSourceComponents_sel+= aSource->GetNSelFitComponents();

			//- Increment source counters for nested sources 
			nSources_sel+= nestedSources_sel.size();//nested sources
			//for(size_t j=0;j<nestedSources_sel.size();j++) nSourceComponents_sel+= nestedSources_sel[j]->GetNFitComponents();		
			for(size_t j=0;j<nestedSources_sel.size();j++) nSourceComponents_sel+= nestedSources_sel[j]->GetNSelFitComponents();		
	
			//- Update nested sources in mother source
			if(nestedSources_sel.empty()) {
				#ifdef LOGGING_ENABLED
					DEBUG_LOG("Clearing nested sources for source "<<aSource->GetName()<<" ...");
				#endif
				aSource->ClearNestedSources();
			}
			else {
				#ifdef LOGGING_ENABLED
					DEBUG_LOG("Setting nested sources (#"<<nestedSources_sel.size()<<") in source "<<aSource->GetName()<<" ...");
				#endif
				aSource->SetNestedSources(nestedSources_sel);
			}
			

			//- Add selected source to collection
			sources_sel.push_back(aSource);
		}
		else
		{

			if(!nestedSources_sel.empty())
			{	
				#ifdef LOGGING_ENABLED
					DEBUG_LOG("Add nested sources to collection as mother sources ...");
				#endif

				//- Increment source counters for nested sources only
				//  Add nested sources to collection as mother sources
				nSources_sel+= nestedSources_sel.size();
				for(size_t j=0;j<nestedSources_sel.size();j++) {
					//nSourceComponents_sel+= nestedSources_sel[j]->GetNFitComponents();
					nSourceComponents_sel+= nestedSources_sel[j]->GetNSelFitComponents();	
					sources_sel.push_back(nestedSources_sel[j]);
				}
			}//close if
		}//close else
		
	}//end loop sources


	//## Print cut stats
	#ifdef LOGGING_ENABLED
		INFO_LOG("#"<<nSources_sel<<"/"<<nSources<<" sources selected");
		INFO_LOG("#"<<nSourceComponents_sel<<"/"<<nSourceComponents<<" source fitted components selected");
	#endif

	std::cout<<"== SOURCE CUT REJECTION STATS =="<<std::endl;
	for (CutMap::const_iterator it = cuts.begin(); it!=cuts.end(); it++){
		std::string cutName= it->first;
		std::cout.width(35); std::cout<<std::left<<cutName<<" - "<<(double)(nSourcesRejectedPerCut[cutName])/(double)(nSources)*100.<<"%"<<std::endl;
	}
	std::cout<<"================================"<<std::endl;

	std::cout<<std::endl;

	std::cout<<"== SOURCE COMPONENTS CUT REJECTION STATS =="<<std::endl;
	for (CutMap::const_iterator it = cuts.begin(); it!=cuts.end(); it++){
		std::string cutName= it->first;
		std::cout.width(35); std::cout<<std::left<<cutName<<" - "<<(double)(nSourceComponentsRejectedPerCut[cutName])/(double)(nSourceComponents)*100.<<"%"<<std::endl;
	}
	std::cout<<"================================"<<std::endl;
	
	return 0;

}//close SelectSources()


bool SourceSelector::ApplyCut(std::string cutName,Source* source,Cut* cut)
{
	//Check source
	if(!source){
		#ifdef LOGGING_ENABLED
			WARN_LOG("Null Source ptr given to apply cut method, selection check returning false!");
		#endif
		return false;
	}

	//Check cut
	if(!cut){
		#ifdef LOGGING_ENABLED
			WARN_LOG("Null cut ptr given to apply cut method, selection check returning false!");
		#endif
		return false;
	}

	//Find cut name in registry
	CutFcnRegistry::iterator it= m_cutFcnRegistry.find(cutName);
	if(m_cutFcnRegistry.empty() || it==m_cutFcnRegistry.end()){
		#ifdef LOGGING_ENABLED
			WARN_LOG("Cut "<<cutName<<" parsed in file is not registered in cut registry, selection check returning true!");
		#endif
		return true; 
	}

	//Check ptr to cut function
	CutFcn fcn= it->second;
	if(!fcn) {
  	#ifdef LOGGING_ENABLED
			WARN_LOG("Cut "<<cutName<<" parsed in file is not registered in cut registry, selection check returning true!");
		#endif
		return true;
	}
                        
	
	//Apply cut
	bool passed= fcn(source,cut);

	return passed;

}//close ApplyCut()

//===========================================
//==         HAS PIXEL AT EDGE CUT
//===========================================
bool SourceSelector::HasPixelsAtEdgeCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;
	bool hasPixelsAtEdge= source->IsAtEdge();
	bool passed= cut->isPassed(hasPixelsAtEdge);
	return passed;

}//close HasPixelsAtEdgeCut()

//===========================================
//==         EXTENDED SOURCE CUT
//===========================================
bool SourceSelector::ExtendedSourceCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;

	bool hasFitInfo= source->HasFitInfo();
	int fitQuality= source->GetFitQuality();
	int fitStatus= source->GetFitStatus();
	int nComponents= 0;
	double redChi2= 0;
	if(hasFitInfo) {
		SourceFitPars fitPars= source->GetFitPars();
		nComponents= source->GetNSelFitComponents();
		double chi2= fitPars.GetChi2();
		double ndf= fitPars.GetNDF();
		redChi2= chi2/ndf;
	}

	double nPixels= static_cast<double>(source->NPix);
	double beamArea= source->GetBeamFluxIntegral();
	if(beamArea<=0){
		#ifdef LOGGING_ENABLED
			WARN_LOG("No beam area info stored for source "<<source->GetName()<<", cannot perform check, returning passed!");
		#endif
		return true;
	}
	double nBeams= nPixels/beamArea;

	int nComponentsThr= 3;
	double nBeamsThr= 10;
	double nBeamsHighThr= 20;
	double redChi2Thr= 10;
	bool isMultiComponent= (nComponents>nComponentsThr); 
	bool largerThanBeam= (nBeams>nBeamsThr);
	bool muchLargerThanBeam= (nBeams>nBeamsHighThr);
	bool poorFit= (redChi2>redChi2Thr);
	bool noFit= (
		!hasFitInfo || 
		(fitQuality==eUnknownFitQuality || fitQuality==eBadFit) ||
		(fitStatus==eFitUnknownStatus || fitStatus==eFitAborted || fitStatus==eFitNotConverged) 
	);

	bool isExtended= (
		isMultiComponent ||
		muchLargerThanBeam || 
		(largerThanBeam && (noFit || poorFit))
	);
	
	return isExtended;
	
}//close ExtendedSourceCut()


//===========================================
//==         COMPACT SOURCE CUT
//===========================================
bool SourceSelector::CompactSourceCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;

	bool hasFitInfo= source->HasFitInfo();
	int fitQuality= source->GetFitQuality();
	int fitStatus= source->GetFitStatus();
	int nComponents= 0;
	double redChi2= 0;
	if(hasFitInfo) {
		SourceFitPars fitPars= source->GetFitPars();
		nComponents= source->GetNSelFitComponents();
		double chi2= fitPars.GetChi2();
		double ndf= fitPars.GetNDF();
		redChi2= chi2/ndf;
	}

	double nPixels= static_cast<double>(source->NPix);
	double beamArea= source->GetBeamFluxIntegral();
	if(beamArea<=0){
		#ifdef LOGGING_ENABLED
			WARN_LOG("No beam area info stored for source "<<source->GetName()<<", cannot perform check, returning passed!");
		#endif
		return true;
	}
	double nBeams= nPixels/beamArea;

	int nComponentsThr= 3;
	double nBeamsThr= 10;
	double nBeamsHighThr= 20;
	double redChi2Thr= 10;
	bool fewComponents= (nComponents<=nComponentsThr); 
	bool smallerThanBeam= (nBeams<=nBeamsThr);
	bool largerThanBeam= (nBeams>nBeamsThr);
	bool goodFit= (
		hasFitInfo && 
		(
			(fitQuality==eMQFit || fitQuality==eHQFit) ||
			(fitStatus==eFitConverged || fitStatus==eFitConvergedWithWarns) ||
			redChi2<=redChi2Thr
		)			
	);

	bool isCompact= (
		fewComponents &&
		(smallerThanBeam || (largerThanBeam && goodFit))
	);
	
	return isCompact;
	
}//close CompactSourceCut()

//===========================================
//==         HAS FIT INFO CUT
//===========================================
bool SourceSelector::HasFitCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;
	bool hasFitInfo= source->HasFitInfo();
	bool passed= cut->isPassed(hasFitInfo);
	return passed;

}//close HasFit()

//===========================================
//==         FIT STATUS CUT
//===========================================
bool SourceSelector::SourceFitStatusCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;
	bool hasFitInfo= source->HasFitInfo();
	//if(!hasFitInfo) return false;
	if(!hasFitInfo) return true;
	int fitStatus= source->GetFitStatus();
	bool passed= cut->isPassed(fitStatus);
	return passed;

}//close SourceFitStatusCut()

//===========================================
//==         NCOMPONENTS CUT
//===========================================
bool SourceSelector::NComponentsCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;
	bool hasFitInfo= source->HasFitInfo();
	int nComponents= 0;
	if(hasFitInfo) {
		//nComponents= source->GetNFitComponents();
		nComponents= source->GetNSelFitComponents();	
	}
	bool passed= cut->isPassed(nComponents);
	#ifdef LOGGING_ENABLED
		DEBUG_LOG("Source "<<source->GetName()<<", hasFitInfo? "<<hasFitInfo<<", nComponents="<<nComponents<<", passed="<<passed);
	#endif

	//If cut is not passed, set fit info to false (to force nselcomponents to 0)
	if(!passed){
		source->SetHasFitInfo(false);
	}	
	
	return passed;

}//close NComponentsCut()

//===========================================
//==         FIT CHI2 CUT
//===========================================
bool SourceSelector::HasGoodFitChi2Cut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;
	bool hasFitInfo= source->HasFitInfo();
	//if(!hasFitInfo) return false;
	if(!hasFitInfo) return true;
	SourceFitPars fitPars= source->GetFitPars();
	double chi2= fitPars.GetChi2();
	double ndf= fitPars.GetNDF();
	double redchi2= chi2/ndf;
	bool passed= cut->isPassed(redchi2);
	return passed;

}//close HasGoodFitChi2()

//===========================================
//==         FIT QUALITY FLAG CUT
//===========================================
bool SourceSelector::SourceFitQualityFlagCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;
	bool hasFitInfo= source->HasFitInfo();
	//if(!hasFitInfo) return false;
	if(!hasFitInfo) return true;
	int fitQuality= source->GetFitQuality();
	bool passed= cut->isPassed(fitQuality);
	return passed;

}//close SourceFitQualityFlagCut()

//===========================================
//==         FLUX CUT
//===========================================
bool SourceSelector::SourceFluxCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;
	bool hasFitInfo= source->HasFitInfo();
	//if(!hasFitInfo) return false;
	if(!hasFitInfo) return true;
	double fluxDensity= 0;
	int status= source->GetFluxDensity(fluxDensity);
	if(status<0) return false;
	bool passed= cut->isPassed(fluxDensity);
	return passed;

}//close SourceFluxCut()

//===========================================
//==    FLUX TO ISLAND FLUX RATIO CUT
//===========================================
bool SourceSelector::SourceFluxToIslandRatioCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;
	bool hasFitInfo= source->HasFitInfo();
	//if(!hasFitInfo) return false;
	if(!hasFitInfo) return true;
	double fluxDensity= 0;
	int status= source->GetFluxDensity(fluxDensity);
	if(status<0) return false;
	double S= source->GetS();
	double fluxRatio= fluxDensity/S;
	bool passed= cut->isPassed(fluxRatio);
	return passed;
	
}//close SourceFluxToIslandRatioCut()


//===========================================
//==         FIT COMPONENT FLUX CUT
//===========================================
bool SourceSelector::SourceComponentFluxCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;

	/*
	bool hasFitInfo= source->HasFitInfo();
	//if(!hasFitInfo) return false;
	if(!hasFitInfo) return true;
	SourceFitPars fitPars= source->GetFitPars();
	int nComponents= source->GetNFitComponents();
	int nComponents_sel= 0;
	std::vector<int> componentsToBeRemoved;

	for(int k=0;k<nComponents;k++)
	{
		double fluxDensity= fitPars.GetComponentFluxDensity(k);
		bool passed= cut->isPassed(fluxDensity);
		if(passed){
			nComponents_sel++;
		}
		else{
			componentsToBeRemoved.push_back(k);
		}
	}//end loop components
	
	//If no components are left, return false (not resetting fitPars here)
	if(nComponents_sel<=0){
		source->SetHasFitInfo(false);
		return false;
	}	

	//Remove components not passing the cut and set update fitPars
	if(!componentsToBeRemoved.empty()){
		fitPars.RemoveComponents(componentsToBeRemoved); 
		source->SetFitPars(fitPars);
	}
	*/

	
	bool hasFitInfo= source->HasFitInfo();
	//if(!hasFitInfo) return false;
	if(!hasFitInfo) return true;
	SourceFitPars fitPars= source->GetFitPars();
	int nComponents= source->GetNFitComponents();
	int nComponents_sel= 0;
	std::vector<int> componentsToBeRemoved;

	for(int k=0;k<nComponents;k++)
	{
		bool isSelected= fitPars.IsSelectedComponent(k);
		if(!isSelected) continue;

		double fluxDensity= fitPars.GetComponentFluxDensity(k);
		bool passed= cut->isPassed(fluxDensity);
		if(passed){
			nComponents_sel++;
		}
		else{
			fitPars.SetSelectedComponent(k,false);
		}
	}//end loop components
	
	//Update fit pars
	source->SetFitPars(fitPars);	
	
	//If no components are left, return false (not resetting fitPars here)
	if(nComponents_sel<=0){
		source->SetHasFitInfo(false);
		return false;
	}	

	return true;

}//close SourceComponentFluxCut()


//===========================================
//==   SOURCE COMPONENT CENTROID CUT
//===========================================
bool SourceSelector::SourceComponentCentroidInsideIslandCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;

	/*
	//Check if has fit 
	bool hasFitInfo= source->HasFitInfo();
	//if(!hasFitInfo) return false;
	if(!hasFitInfo) return true;

	//Check if has parameters & centroid
	if( (source->GetContours()).size()<=0) {
		#ifdef LOGGING_ENABLED
			WARN_LOG("No contour stored for this source, cannot perform check, returning passed!");
		#endif
		return true;
	}
	
	//Retrieve contour & fit pars
	Contour* contour= (source->GetContours())[0];
	SourceFitPars fitPars= source->GetFitPars();
	int nComponents= source->GetNFitComponents();
	int nComponents_sel= 0;
	std::vector<int> componentsToBeRemoved;

	//Check if component centroid is inside source island contour
	for(int k=0;k<nComponents;k++)
	{
		double x0= fitPars.GetParValue(k,"x0");	
		double y0= fitPars.GetParValue(k,"y0");
		bool isInsideContour= contour->IsPointInsideContour(x0,y0);
		bool passed= cut->isPassed(isInsideContour);
		if(passed){
			nComponents_sel++;
		}
		else{
			componentsToBeRemoved.push_back(k);
		}
	}//end loop components

	//If no components are left, return false (not resetting fitPars here)
	if(nComponents_sel<=0){
		source->SetHasFitInfo(false);
		return false;
	}	

	//Remove components not passing the cut and set update fitPars
	if(!componentsToBeRemoved.empty()){
		fitPars.RemoveComponents(componentsToBeRemoved); 
		source->SetFitPars(fitPars);
	}
	*/

	//Check if has fit 
	bool hasFitInfo= source->HasFitInfo();
	//if(!hasFitInfo) return false;
	if(!hasFitInfo) return true;

	//Check if has parameters & centroid
	if( (source->GetContours()).size()<=0) {
		#ifdef LOGGING_ENABLED
			WARN_LOG("No contour stored for this source, cannot perform check, returning passed!");
		#endif
		return true;
	}
	
	//Retrieve contour & fit pars
	Contour* contour= (source->GetContours())[0];
	SourceFitPars fitPars= source->GetFitPars();
	int nComponents= source->GetNFitComponents();
	int nComponents_sel= 0;
	std::vector<int> componentsToBeRemoved;

	//Check if component centroid is inside source island contour
	for(int k=0;k<nComponents;k++)
	{
		bool isSelected= fitPars.IsSelectedComponent(k);
		if(!isSelected) continue;

		double x0= fitPars.GetParValue(k,"x0");	
		double y0= fitPars.GetParValue(k,"y0");
		bool isInsideContour= contour->IsPointInsideContour(x0,y0);
		bool passed= cut->isPassed(isInsideContour);
		if(passed){
			nComponents_sel++;
		}
		else{
			fitPars.SetSelectedComponent(k,false);
		}
	}//end loop components

	//Update fit pars
	source->SetFitPars(fitPars);	
	
	//If no components are left, return false (not resetting fitPars here)
	if(nComponents_sel<=0){
		source->SetHasFitInfo(false);
		return false;
	}	

	return true;

}//close SourceComponentCentroidInsideIslandCut()


//==============================================
//==   SOURCE COMPONENT CENTROID DISTANCE CUT
//==============================================
bool SourceSelector::SourceComponentCentroidDistanceCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;

	//Check if has fit 
	bool hasFitInfo= source->HasFitInfo();
	//if(!hasFitInfo) return false;
	if(!hasFitInfo) return true;

	SourceFitPars fitPars= source->GetFitPars();
	int nComponents= source->GetNFitComponents();
	int nSelComponents= source->GetNSelFitComponents();

	#ifdef LOGGING_ENABLED
		DEBUG_LOG("BEFORE CUT: Source "<<source->GetName()<<": nComponents="<<nComponents<<", nSelComponents="<<nSelComponents);
	#endif
	
	//Check number of components
	if(nSelComponents<=0) return false;//cut not passed with no components (this should not occur at this stage)
	if(nSelComponents==1) return true;//cut always passed with just 1 one component

	//Sort components by descending peak flux
	std::vector<double> peakFluxes;
	std::vector<double> peakFluxes_sorted;
	std::vector<size_t> sorting_indexes;
	for(int k=0;k<nComponents;k++){
		double A= fitPars.GetParValue(k,"A");	
		peakFluxes.push_back(A);
	}
	CodeUtils::sort_descending(peakFluxes,peakFluxes_sorted,sorting_indexes);


	//Check if component centroid are separated by more than specified cut
	for(size_t i=0;i<sorting_indexes.size();i++)
	{
		int componentId_i= sorting_indexes[i];
		bool isSelected_i= fitPars.IsSelectedComponent(componentId_i);
		if(!isSelected_i) continue;
		double x0_i= fitPars.GetParValue(componentId_i,"x0");	
		double y0_i= fitPars.GetParValue(componentId_i,"y0");

		for(size_t j=i+1;j<sorting_indexes.size();j++)
		{
			int componentId_j= sorting_indexes[j];
			bool isSelected_j= fitPars.IsSelectedComponent(componentId_j);
			if(!isSelected_j) continue;
			double x0_j= fitPars.GetParValue(componentId_j,"x0");	
			double y0_j= fitPars.GetParValue(componentId_j,"y0");
			double dx= fabs(x0_i-x0_j);
			double dy= fabs(y0_i-y0_j);
			//double d= sqrt( (x0_i-x0_j)*(x0_i-x0_j) + (y0_i-y0_j)*(y0_i-y0_j) );
			bool passed_x= cut->isPassed(dx);
			bool passed_y= cut->isPassed(dy);
			bool passed= (passed_x || passed_y);
			if(!passed){//remove fainter component is (i,j) are too close
				fitPars.SetSelectedComponent(componentId_j,false);
				#ifdef LOGGING_ENABLED
					DEBUG_LOG("Source "<<source->GetName()<<": deselect component "<<componentId_j<<" as too close to component "<<componentId_i<<" (dx="<<dx<<", dy="<<dy<<")");
				#endif
			}
		}//end loop components
	}//end loop components

	//Update fit pars
	source->SetFitPars(fitPars);

	//If no components are left, return false (do this after setting updating source fit pars
	int nComponents_sel= source->GetNSelFitComponents();
	#ifdef LOGGING_ENABLED
		DEBUG_LOG("AFTER CUT: Source "<<source->GetName()<<": nComponents="<<nComponents<<", nSelComponents="<<nComponents_sel);
	#endif
	if(nComponents_sel<=0){
		source->SetHasFitInfo(false);
		return false;
	}	

	return true;

}//close SourceComponentCentroidDistanceCut()


//===========================================
//==   SOURCE COMPONENT PEAK FLUX CUT
//===========================================
bool SourceSelector::SourceComponentPeakFluxCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;
	
	//Check if has fit 
	bool hasFitInfo= source->HasFitInfo();
	//if(!hasFitInfo) return false;
	if(!hasFitInfo) return true;

	double Smax= source->GetSmax();
	SourceFitPars fitPars= source->GetFitPars();
	int nComponents= source->GetNFitComponents();
	int nComponents_sel= 0;
	
	//Check if component fitted peak flux is smaller than max island flux
	for(int k=0;k<nComponents;k++)
	{
		bool isSelected= fitPars.IsSelectedComponent(k);
		if(!isSelected) continue;

		double A= fitPars.GetParValue(k,"A");	
		double peakFluxRatio= A/Smax;
		bool passed= cut->isPassed(peakFluxRatio);
		if(passed){
			nComponents_sel++;
		}
		else{
			fitPars.SetSelectedComponent(k,false);
		}
	}//end loop components

	//Update fit pars
	source->SetFitPars(fitPars);

	//If no components are left, return false (not resetting fitPars here)
	if(nComponents_sel<=0){
		source->SetHasFitInfo(false);
		return false;
	}	

	return true;

}//close SourceComponentPeakFluxCut()


//==============================================
//==   SOURCE COMPONENT PEAK SIGNIFICANCE CUT
//==============================================
bool SourceSelector::SourceComponentPeakSignificanceCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;
	
	//Check if has fit 
	bool hasFitInfo= source->HasFitInfo();
	//if(!hasFitInfo) return false;
	if(!hasFitInfo) return true;

	double nPixels= static_cast<double>(source->NPix);
	double bkgSum= source->GetBkgSum();
	double bkgRMSSum= source->GetBkgRMSSum();
	double bkgMean= bkgSum/nPixels;
	double rmsMean= bkgRMSSum/nPixels;
	if(rmsMean==0){
		#ifdef LOGGING_ENABLED
			WARN_LOG("No bkg info stored, returning passed!");
		#endif
		return true;
	}

	SourceFitPars fitPars= source->GetFitPars();
	int nComponents= source->GetNFitComponents();
	int nComponents_sel= 0;
	
	//Check if component centroid is inside source island contour
	for(int k=0;k<nComponents;k++)
	{
		bool isSelected= fitPars.IsSelectedComponent(k);
		if(!isSelected) continue;

		double A= fitPars.GetParValue(k,"A");	
		double Z= (A-bkgMean)/rmsMean;
		bool passed= cut->isPassed(Z);
		if(passed){
			nComponents_sel++;
		}
		else{
			fitPars.SetSelectedComponent(k,false);
		}
	}//end loop components

	//Update fit pars
	source->SetFitPars(fitPars);

	//If no components are left, return false (not resetting fitPars here)
	if(nComponents_sel<=0){
		source->SetHasFitInfo(false);
		return false;
	}	

	return true;

}//close SourceComponentPeakSignificanceCut()



//==============================================
//==   SOURCE COMPONENT PEAK SNR CUT
//==============================================
bool SourceSelector::SourceComponentPeakSNRCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;
	
	//Check if has fit 
	bool hasFitInfo= source->HasFitInfo();
	//if(!hasFitInfo) return false;
	if(!hasFitInfo) return true;

	double nPixels= static_cast<double>(source->NPix);
	double bkgRMSSum= source->GetBkgRMSSum();
	double rmsMean= bkgRMSSum/nPixels;
	if(rmsMean==0){
		#ifdef LOGGING_ENABLED
			WARN_LOG("No bkg info stored, returning passed!");
		#endif
		return true;
	}

	SourceFitPars fitPars= source->GetFitPars();
	int nComponents= source->GetNFitComponents();
	int nComponents_sel= 0;
	
	//Check if component centroid is inside source island contour
	for(int k=0;k<nComponents;k++)
	{
		bool isSelected= fitPars.IsSelectedComponent(k);
		if(!isSelected) continue;

		double A= fitPars.GetParValue(k,"A");	
		double SNR= A/rmsMean;
		bool passed= cut->isPassed(SNR);
		if(passed){
			nComponents_sel++;
		}
		else{
			fitPars.SetSelectedComponent(k,false);
		}
	}//end loop components

	//Update fit pars
	source->SetFitPars(fitPars);

	//If no components are left, return false (not resetting fitPars here)
	if(nComponents_sel<=0){
		source->SetHasFitInfo(false);
		return false;
	}	

	return true;

}//close SourceComponentPeakSNRCut()

//==================================================
//==   SOURCE COMPONENT INTEGRATED/PEAK FLUX CUT
//==================================================

bool SourceSelector::SourceComponentIntToPeakFluxCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;
	
	//Check if has fit 
	bool hasFitInfo= source->HasFitInfo();
	//if(!hasFitInfo) return false;
	if(!hasFitInfo) return true;

	double nPixels= static_cast<double>(source->NPix);
	double bkgRMSSum= source->GetBkgRMSSum();
	double rmsMean= bkgRMSSum/nPixels;
	if(rmsMean==0){
		#ifdef LOGGING_ENABLED
			WARN_LOG("No bkg info stored, returning passed!");
		#endif
		return true;
	}

	SourceFitPars fitPars= source->GetFitPars();
	int nComponents= source->GetNFitComponents();
	int nComponents_sel= 0;
	double beamArea= source->GetBeamFluxIntegral();
	if(beamArea<=0){
		#ifdef LOGGING_ENABLED
			WARN_LOG("No beam area info stored, returning passed!");
		#endif
		return true;
	}
	
	//Check if component integrated/peak is passing the cut
	//NB: Sint/Speak-b/SN
	double b= 2.03;//XXL survey criterion
	
	for(int k=0;k<nComponents;k++)
	{
		bool isSelected= fitPars.IsSelectedComponent(k);
		if(!isSelected) continue;

		double Speak= fitPars.GetParValue(k,"A");	
		double SNR= Speak/rmsMean;
		double fluxDensity= fitPars.GetComponentFluxDensity(k);
		double Sint= fluxDensity/beamArea;
		double x= Sint/Speak - b/SNR;
		bool passed= cut->isPassed(x);
		if(passed){
			nComponents_sel++;
		}
		else{
			fitPars.SetSelectedComponent(k,false);
		}
	}//end loop components

	//Update fit pars
	source->SetFitPars(fitPars);

	//If no components are left, return false (not resetting fitPars here)
	if(nComponents_sel<=0){
		source->SetHasFitInfo(false);
		return false;
	}	

	return true;


}//close SourceComponentIntToPeakFluxCut()


//==============================================
//==   SOURCE COMPONENT MORPH ID CUT
//==============================================
bool SourceSelector::SourceComponentMorphCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;
	
	//Check if has fit 
	bool hasFitInfo= source->HasFitInfo();
	//if(!hasFitInfo) return false;
	if(!hasFitInfo) return true;

	SourceFitPars fitPars= source->GetFitPars();
	int nComponents= source->GetNFitComponents();
	int nComponents_sel= 0;
	
	//Check if component centroid is inside source island contour
	for(int k=0;k<nComponents;k++)
	{
		bool isSelected= fitPars.IsSelectedComponent(k);
		if(!isSelected) continue;

		int morphId;
		fitPars.GetComponentMorphId(morphId,k);
		bool passed= cut->isPassed(morphId);
		if(passed){
			nComponents_sel++;
		}
		else{
			fitPars.SetSelectedComponent(k,false);
		}
	}//end loop components

	//Update fit pars
	source->SetFitPars(fitPars);

	//If no components are left, return false (not resetting fitPars here)
	if(nComponents_sel<=0){
		source->SetHasFitInfo(false);
		return false;
	}	
	
	return true;

}//close SourceComponentMorphCut()

//==============================================
//==   SOURCE COMPONENT SOURCENESS CUT
//==============================================
bool SourceSelector::SourceComponentSourcenessCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;

	//Check if has fit 
	bool hasFitInfo= source->HasFitInfo();
	//if(!hasFitInfo) return false;
	if(!hasFitInfo) return true;

	SourceFitPars fitPars= source->GetFitPars();
	int nComponents= source->GetNFitComponents();
	int nComponents_sel= 0;
	
	//Check if component centroid is inside source island contour
	for(int k=0;k<nComponents;k++)
	{
		bool isSelected= fitPars.IsSelectedComponent(k);
		if(!isSelected) continue;

		int sourceness;
		fitPars.GetComponentSourcenessId(sourceness,k);
		bool passed= cut->isPassed(sourceness);
		if(passed){
			nComponents_sel++;
		}
		else{
			fitPars.SetSelectedComponent(k,false);
		}
	}//end loop components

	//Update fit pars
	source->SetFitPars(fitPars);

	//If no components are left, return false (not resetting fitPars here)
	if(nComponents_sel<=0){
		source->SetHasFitInfo(false);
		return false;
	}	

	return true;

}//close SourceComponentSourcenessCut()


bool SourceSelector::SourceComponentEccentricityRatioCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;

	//Check if has fit 
	bool hasFitInfo= source->HasFitInfo();
	//if(!hasFitInfo) return false;
	if(!hasFitInfo) return true;

	SourceFitPars fitPars= source->GetFitPars();
	int nComponents= source->GetNFitComponents();
	int nComponents_sel= 0;
	
	//Check if component ellipse eccentricity is in range
	for(int k=0;k<nComponents;k++)
	{
		bool isSelected= fitPars.IsSelectedComponent(k);
		if(!isSelected) continue;

		double E= fitPars.GetComponentFitEllipseEccentricity(k);
		double E_beam= fitPars.GetComponentBeamEllipseEccentricity(k);
		
		//Skip if source eccentricities was not computed
		if(E<0 || E_beam<0){
			#ifdef LOGGING_ENABLED
				WARN_LOG("Fit ellipse and/or beam ellipse eccentricities not computed (E="<<E<<", E_beam="<<E_beam<<"), skipping check and accepting component...");
			#endif
			nComponents_sel++;
			continue;
		}
		if(E_beam==0){
			#ifdef LOGGING_ENABLED
				WARN_LOG("Beam eccentricity is zero (circular beam), ratio cut undefined, skipping and accepting component...");
			#endif
			nComponents_sel++;
			continue;
		}

		double E_ratio= E/E_beam;
		bool passed= cut->isPassed(E_ratio);
		
		if(passed){
			nComponents_sel++;
		}
		else{
			fitPars.SetSelectedComponent(k,false);
		}

	}//end loop components
	
	//Update fit pars
	source->SetFitPars(fitPars);

	//If no components are left, return false (not resetting fitPars here)
	if(nComponents_sel<=0){
		source->SetHasFitInfo(false);
		return false;
	}	

	return true;

}//close SourceComponentEccentricityRatioCut()


bool SourceSelector::SourceComponentEccentricityAbsCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;

	//Check if has fit
	bool hasFitInfo= source->HasFitInfo();
	if(!hasFitInfo) return true;

	SourceFitPars fitPars= source->GetFitPars();
	int nComponents= source->GetNFitComponents();
	int nComponents_sel= 0;

	//Check if component absolute ellipse eccentricity is in range
	//This cut is meant for circular beams where the ratio cut is undefined.
	//A genuine compact component convolved with a circular beam should be
	//nearly circular, i.e. E_source ~ 0.
	for(int k=0;k<nComponents;k++)
	{
		bool isSelected= fitPars.IsSelectedComponent(k);
		if(!isSelected) continue;

		double E= fitPars.GetComponentFitEllipseEccentricity(k);

		//Skip if eccentricity was not computed
		if(E<0){
			#ifdef LOGGING_ENABLED
				WARN_LOG("Fit ellipse eccentricity not computed (E="<<E<<"), skipping check and accepting component...");
			#endif
			nComponents_sel++;
			continue;
		}

		bool passed= cut->isPassed(E);
		if(passed){
			nComponents_sel++;
		}
		else{
			fitPars.SetSelectedComponent(k,false);
		}

	}//end loop components

	//Update fit pars
	source->SetFitPars(fitPars);

	//If no components are left return false
	if(nComponents_sel<=0){
		source->SetHasFitInfo(false);
		return false;
	}

	return true;

}//close SourceComponentEccentricityAbsCut()

bool SourceSelector::SourceComponentBeamAreaRatioCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;

	//Check if has fit 
	bool hasFitInfo= source->HasFitInfo();
	//if(!hasFitInfo) return false;
	if(!hasFitInfo) return true;

	SourceFitPars fitPars= source->GetFitPars();
	int nComponents= source->GetNFitComponents();
	int nComponents_sel= 0;
	
	//Check if component ellipse eccentricity is in range
	for(int k=0;k<nComponents;k++)
	{
		bool isSelected= fitPars.IsSelectedComponent(k);
		if(!isSelected) continue;

		double A= fitPars.GetComponentFitEllipseArea(k);
		double A_beam= fitPars.GetComponentBeamEllipseArea(k);
		
		if(A==0 || A_beam==0){
			#ifdef LOGGING_ENABLED
				WARN_LOG("Fit ellipse and/or beam ellipse areas are =0 (hint: check if they were computed), skipping check and accepting component...");
			#endif
			continue;
		}

		double A_ratio= A/A_beam;
		bool passed= cut->isPassed(A_ratio);
		if(passed){
			nComponents_sel++;
		}
		else{
			fitPars.SetSelectedComponent(k,false);
		}

	}//end loop components
	
	//Update fit pars
	source->SetFitPars(fitPars);

	//If no components are left, return false (not resetting fitPars here)
	if(nComponents_sel<=0){
		source->SetHasFitInfo(false);
		return false;
	}	

	return true;

}//close SourceComponentBeamAreaRatioCut()

//===========================================
//==         NPIXELS CUT
//===========================================
bool SourceSelector::NPixelsCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;
	long int nPixels= source->NPix;
	bool passed= cut->isPassed(nPixels);
	return passed;

}//close NPixelsCut()

//===========================================
//==         MIN BOUNDING BOX CUT
//===========================================
bool SourceSelector::MinBoundingBoxCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;

	//Check for line-like source
	if( (source->GetContours()).size()<=0) {
		#ifdef LOGGING_ENABLED
			WARN_LOG("No contour stored for this source, cannot perform check, returning passed!");
		#endif
		return true;
	}

	double BoundingBoxMin= ((source->GetContours())[0])->BoundingBoxMin;
	bool passed= cut->isPassed(BoundingBoxMin);
	return passed;

}//close MinBoundingBoxCut()


//===========================================
//==       GOOD SOURCE FLAG CUT
//===========================================
bool SourceSelector::GoodSourceFlagCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;
	bool isGoodSource= source->IsGoodSource();
	bool passed= cut->isPassed(isGoodSource);
	return passed;

}//close GoodSourceFlagCut()


//===========================================
//==    CONTOUR CIRCULARITY RATIO CUT
//===========================================
bool SourceSelector::CircularityRatioCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;
	//Check source has parameters
	if(!source->HasParameters()) {	
		#ifdef LOGGING_ENABLED
			WARN_LOG("No parameters are available for this source (did you compute them?), returning passed!");
		#endif
		return true;
	}
	
	//Check for contours
	if( (source->GetContours()).size()<=0) {
		#ifdef LOGGING_ENABLED
			WARN_LOG("No contour stored for this source, cannot perform check, returning passed!");
		#endif
		return true;
	}

	double circRatio= ((source->GetContours())[0])->CircularityRatio;
	bool passed= cut->isPassed(circRatio);
	return passed;

}//close CircularityRatioCut()


//===========================================
//==    CONTOUR ELONGATION CUT
//===========================================
bool SourceSelector::ElongationCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;
	//Check source has parameters
	if(!source->HasParameters()) {	
		#ifdef LOGGING_ENABLED
			WARN_LOG("No parameters are available for this source (did you compute them?), returning passed!");
		#endif
		return true;
	}
	
	//Check for contours
	if( (source->GetContours()).size()<=0) {
		#ifdef LOGGING_ENABLED
			WARN_LOG("No contour stored for this source, cannot perform check, returning passed!");
		#endif
		return true;
	}

	double elongation= ((source->GetContours())[0])->Elongation;
	bool passed= cut->isPassed(elongation);
	return passed;

}//close ElongationCut()

//===========================================
//==    CONTOUR ELLIPSE AREA RATIO CUT
//===========================================
bool SourceSelector::EllipseAreaRatioCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;
	//Check source has parameters
	if(!source->HasParameters()) {	
		#ifdef LOGGING_ENABLED
			WARN_LOG("No parameters are available for source "<<source->GetName()<<" (did you compute them?), returning passed!");
		#endif
		return true;
	}
	
	//Check for contours
	if( (source->GetContours()).size()<=0) {
		#ifdef LOGGING_ENABLED
			WARN_LOG("No contour stored for source "<<source->GetName()<<", cannot perform check, returning passed!");
		#endif
		return true;
	}

	//Check for ellipse fit
	Contour* contour= (source->GetContours())[0];
	if(!contour->HasEllipseFit){
		#ifdef LOGGING_ENABLED
			WARN_LOG("No contour stored for source "<<source->GetName()<<", cannot perform check, returning passed!");
		#endif
		return true;
	}

	double ellipseAreaRatio= contour->EllipseAreaRatio;
	bool passed= cut->isPassed(ellipseAreaRatio);
	return passed;

}//close EllipseAreaRatioCut()

//===========================================
//==    BEAM AREA RATIO CUT
//===========================================
bool SourceSelector::BeamAreaRatioCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;

	//Check number of beams contained in source
	double nPixels= static_cast<double>(source->NPix);
	double beamArea= source->GetBeamFluxIntegral();
	if(beamArea<=0){
		#ifdef LOGGING_ENABLED
			WARN_LOG("No beam area info stored for source "<<source->GetName()<<", cannot perform check, returning passed!");
		#endif
		return true;
	}
	
	//Check cut
	double nBeams= nPixels/beamArea;
	bool passed= cut->isPassed(nBeams);
	return passed;

}//close BeamAreaRatioCut()


//===========================================
//==    SOURCE MORPH ID CUT
//===========================================
bool SourceSelector::SourceMorphCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;
	int morphId= source->MorphId;
	bool passed= cut->isPassed(morphId);
	return passed;

}//close SourceMorphCut()

//===========================================
//==    SOURCENESS CUT
//===========================================
bool SourceSelector::SourcenessCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;
	int sourceness= source->SourcenessId;
	bool passed= cut->isPassed(sourceness);
	return passed;

}//close SourcenessCut()

//===========================================
//==    SOURCE SIM TYPE CUT
//===========================================
bool SourceSelector::SourceSimTypeCut(Source* source,Cut* cut)
{
	if(cut && !cut->isEnabled()) return true;
	int type= source->SimType;
	bool passed= cut->isPassed(type);
	return passed;

}//close SourceSimTypeCut()

}//close namespace

