/*
 * \brief: damage_core.cpp: core for the damage solution
 */

#include "./cores.h"
#include "../toolkits/toolkits.h"
#include "../classes/classes.h"
#include "../shared/shared.h"
#include "../modules/modules.h"
#include "../solutionsequences/solutionsequences.h"

void damage_core(FemModel* femmodel){

	/*Start profiler*/
	femmodel->profiler->Start(DAMAGECORE);

	/*intermediary*/
	int    damage_model;
	bool   save_results;
	bool   dakota_analysis     = false;
	int    domaintype;
	int    solution_type,stabilization;
	int    numoutputs          = 0;
	char   **requested_outputs = NULL;

	//first recover parameters common to all solutions
	femmodel->parameters->FindParam(&damage_model,DamageModelEnum);
	femmodel->parameters->FindParam(&save_results,SaveResultsEnum);
	femmodel->parameters->FindParam(&solution_type,SolutionTypeEnum);
	femmodel->parameters->FindParam(&domaintype,DomainTypeEnum);
	femmodel->parameters->FindParam(&numoutputs,DamageEvolutionNumRequestedOutputsEnum);
	if(numoutputs) femmodel->parameters->FindParam(&requested_outputs,&numoutputs,DamageEvolutionRequestedOutputsEnum);
	femmodel->parameters->FindParam(&stabilization,DamageStabilizationEnum);

	/*Using default damage model*/
	if (damage_model==DamageEvolutionEnum){
		/*activate configuration*/
		femmodel->SetCurrentConfiguration(DamageEvolutionAnalysisEnum);

		DamageEvolutionAnalysis* analysis = new DamageEvolutionAnalysis();
		int damagelaw;
		femmodel->parameters->FindParam(&damagelaw,DamageLawEnum);

		/*Set fields as old*/
		if(domaintype==Domain3DEnum || domaintype==Domain2DverticalEnum){
			InputDuplicatex(femmodel,DamageDEnum,DamageDOldEnum);
		}
		else{
			InputDuplicatex(femmodel,DamageDbarEnum,DamageDbarOldEnum);
		}

		if(damagelaw!=0 && damagelaw!=10){
			if(VerboseSolution()) _printf0_("   update effective stress\n");
			analysis->ComputeEffectiveStress(femmodel);
			if(VerboseSolution()) _printf0_("   update stress equivalent\n");
			analysis->ComputeStressEquivalent(femmodel);
		}

		if(VerboseSolution()) _printf0_("   computing damage\n");
		Damagex(femmodel); /* optionally calculate damage analytically first */

		if(VerboseSolution()) _printf0_("   update damage input F\n");
		analysis->ComputeDamageFInput(femmodel);

		if(VerboseSolution()) _printf0_("   update residual term\n");
		analysis->ComputeSUPGResidual(femmodel);

		/*Solve for damage transport*/
		if(stabilization==3){ /* FCT */
			solutionsequence_fct(femmodel);
		}
		else if((stabilization==4) || (stabilization==5) || (stabilization==6) || (stabilization==10)){ /* CG: SUPG*/
			solutionsequence_damage_nonlinear(femmodel);
		}else{ /* default settings: Artificial diffusion, streamline upwinding*/
			solutionsequence_linear(femmodel);
		}

		/*Clear analysis*/
		delete analysis;

		if(domaintype==Domain2DhorizontalEnum){
			/*Duplicate DamageDbar to DamageD*/
			InputDuplicatex(femmodel,DamageDbarEnum,DamageDEnum);	
		}
		else if((domaintype==Domain3DEnum) | (domaintype==Domain2DverticalEnum)){
			/* Depth average for DamageDbar in 3D and 2D vertical domain */
			femmodel->parameters->SetParam(DamageDEnum,InputToDepthaverageInEnum);
			femmodel->parameters->SetParam(DamageDbarEnum,InputToDepthaverageOutEnum);
			depthaverage_core(femmodel);
			
			femmodel->parameters->SetParam(DamageDbarEnum,InputToExtrudeEnum);
			extrudefrombase_core(femmodel);
		}
	}
	else{
		_error_("Damage model "<< EnumToStringx(damage_model) <<" not supported yet");
	}

	if(save_results){
		femmodel->RequestedOutputsx(&femmodel->results,requested_outputs,numoutputs);
	}

	/*Free resources:*/
	if(numoutputs){
		for(int i=0;i<numoutputs;i++){
			xDelete<char>(requested_outputs[i]);
		}
		xDelete<char*>(requested_outputs);
	}

	/*End profiler*/
	femmodel->profiler->Stop(DAMAGECORE);
}
