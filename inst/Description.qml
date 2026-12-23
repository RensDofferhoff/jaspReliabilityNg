import QtQuick
import JASP.Module

Description
{
	name		: "jaspReliabilityNg"
	title		: qsTr("Reliability (NeoR)")
	description	: qsTr("Quantify the reliability of test scores")
	icon		: "reliability_icon_classic.svg"
	hasWrappers	: false
	preloadData	: false

	GroupTitle
	{
		title:	qsTr("Classical")
		icon:	"reliability_icon_classic.svg"
	}

	Analysis
	{
		title:	qsTr("Reliability")
		qml: 	"reliabilityUnidimensionalFrequentist.qml"
		func: 	"reliabilityUnidimensionalFrequentist"
	}

	Analysis
	{
		title: 	qsTr("Multidimensional Reliability")
		menu: 	qsTr("Multidimensional Reliability")
		qml: 	"reliabilityMultidimensionalFrequentist.qml"
		func: 	"reliabilityMultidimensionalFrequentist"
	}

	Analysis
	{
		title:	qsTr("Intraclass Correlation")
		qml: 	"intraclassCorrelation.qml"
		func: 	"intraclassCorrelation"
	}

	Analysis
	{
		title:	qsTr("Rater Agreement")
		qml: 	"raterAgreement.qml"
		func: 	"raterAgreement"
	}

	Analysis
	{
		title:	qsTr("Bland-Altman Plots")
		qml: 	"blandAltman.qml"
		func: 	"blandAltman"
	}

	Analysis
	{
		title:	qsTr("Standard Error of Measurement")
		qml: 	"standardErrorOfMeasurement.qml"
		func: 	"standardErrorOfMeasurement"
	}

	Separator {}

	GroupTitle
	{
		title:	qsTr("Bayesian")
		icon:	"reliability_icon_bayesian.svg"
	}

	Analysis
	{
		title: 	qsTr("Bayesian Reliability")
		menu: 	qsTr("Reliability")
		qml: 	"reliabilityUnidimensionalBayesian.qml"
		func: 	"reliabilityUnidimensionalBayesian"
	}

	Analysis
	{
		title: 	qsTr("Bayesian Multidimensional Reliability")
		menu: 	qsTr("Multidimensional Reliability")
		qml: 	"reliabilityMultidimensionalBayesian.qml"
		func: 	"reliabilityMultidimensionalBayesian"
	}

	Analysis
	{
		title: 	qsTr("Bayesian Rater Agreement")
		menu: 	qsTr("Rater Agreement")
		qml: 	"raterAgreementBayesian.qml"
		func: 	"raterAgreementBayesian"
	}
}
