/*
 @author: Mahmoud Althakeel
mahmoud.althakeel@cern.ch

Factory for IDEA muon system — o1_v02 (sequence-based layer configuration)

New in this version vs o1_v01:
  <Barrel> and <Endcap> now accept an explicit ordered sequence of <layer>
  child elements instead of fixed numDetectorLayers/numYokes counts.
  This allows arbitrary detector/absorber arrangements, e.g.:
    two detector layers → one absorber → one detector → one absorber

Expected XML structure:
<detector type="muonSystem_o1_v02" ...>
  <dimensions x="chamberHalfThickness" y="chamberHalfY" z="chamberHalfZ" .../>
  <generalParameters numSides="..." overlapY="..." overlapZ="..." clearance="..."/>

  <Barrel rmin="..." length="...">
    <layer type="detector"/>
    <layer type="detector"/>
    <layer type="absorber" thickness="300*mm" material="G4_Fe"/>
    <layer type="detector"/>
    <layer type="absorber" thickness="300*mm" material="G4_Fe"/>
  </Barrel>

  <Endcap rmin="..." z_offset="...">
    <layer type="detector"/>
    <layer type="detector"/>
    <layer type="absorber" thickness="300*mm" material="G4_Fe"/>
    <layer type="detector"/>
    <layer type="absorber" thickness="300*mm" material="G4_Fe"/>
  </Endcap>

  <!-- mRWELL chamber slices (same as o1) -->
  <slice x="..." material="..." [sensitive="true"] [vis="..."]/>
  ...
</detector>

Options (all optional):
  <sensitive type="tracker|calorimeter"/>   hit type, default tracker (SimTrackerHit) as for the muon chambers
  overlapY <= 0 and overlapZ <= 0           chambers do not overlap (e.g. calorimeter tile boards, with
                                            overlapY = overlapZ = -clearance): no chamber tilts, a barrel detector
                                            layer is 1 row of (chamber + clearance), an endcap one 2 rows in z.
                                            A positive overlap gives the muon-chamber layout (tilts, 2 rows).
  generalParameters layeredCalorimeterData  DDRec LayeredCalorimeterData on the barrel and endcap DetElements
                                            (layer description for reconstruction), default true
  Chambers of the same size share one volume (less memory); each placement has its own DetElements.
  <type_flags type="..."/>                  detector type flags (e.g. DetType_CALORIMETER + DetType_HADRONIC)

Sequence rules:
  - Layers are placed in the order listed (innermost = first).
  - Each <layer type="detector"> has the same chamber thickness derived from
    the <dimensions> element (same as o1).
  - Each <layer type="absorber"> requires thickness and material attributes
    (type="radiator", the old name, is still accepted).
  - repeat="N" on a <layer> repeats that layer N times; <layers repeat="N"> ... </layers> repeats the
    group of layers inside it N times, e.g. 39 x (absorber + detector).
  - Endcap sequence is mirrored (reversed) for the negative endcap so that
    detector layer 0 is always closest to the IP in both endcaps.
*/

#include "DD4hep/DetFactoryHelper.h"
#include "DDRec/DetectorData.h"
#include "DDRec/Surface.h"
#include "XML/DocumentHandler.h"
#include "XML/Utilities.h"
#include "XML/XMLElements.h"
#include <cmath>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace std;
using namespace dd4hep;
using dd4hep::rec::SurfaceType;
using dd4hep::rec::Vector3D;
using dd4hep::rec::VolCylinder;
using dd4hep::rec::VolPlane;
using dd4hep::rec::volSurfaceList;

// ---------------------------------------------------------------------------
// Helper: one entry in the ordered layer sequence
// ---------------------------------------------------------------------------
struct LayerSpec {
  std::string type;        // "detector" or "absorber(yoke)"
  double thickness;        // full thickness (not half-length)
  dd4hep::Material matObj; // set only for type=="absorber"
};

// One slice of the chamber stack (used for the LayeredCalorimeterData)
struct ChamberSlice {
  dd4hep::Material material;
  double thickness; // full thickness
  bool sensitive;
};

// LayeredCalorimeterData of one part (barrel or endcap): one calorimeter layer = the absorbers in front of a detector
// layer + that detector layer. The sensitive slice is taken in the inner row of chambers of the detector layer.
static dd4hep::rec::LayeredCalorimeterData* makeLayeredCalorimeterData(
    dd4hep::rec::LayeredCalorimeterData::LayoutType layoutType, const std::vector<LayerSpec>& sequence,
    double firstLayerDistance, const std::vector<ChamberSlice>& slices, double chamberHalfThickness, int numRows,
    double rmin, double rmax, double zmin, double zmax, int numSides, double cellSize0, double cellSize1) {
  auto* caloData = new dd4hep::rec::LayeredCalorimeterData;
  caloData->layoutType = layoutType;
  caloData->extent[0] = rmin;
  caloData->extent[1] = rmax;
  caloData->extent[2] = zmin;
  caloData->extent[3] = zmax;
  caloData->extent[4] = 0.0;
  caloData->extent[5] = 0.0;
  caloData->inner_symmetry = numSides;
  caloData->outer_symmetry = numSides;
  caloData->inner_phi0 = 0.0; // a polygon face is normal to the x axis
  caloData->outer_phi0 = 0.0;
  caloData->phi0 = 0.0;
  caloData->gap0 = 0.0;
  caloData->gap1 = 0.0;
  caloData->gap2 = 0.0;

  double distance = firstLayerDistance; // distance from the IP of the current sequence entry
  double layerStart = firstLayerDistance;
  double absorberThickness = 0.0, absorberX0 = 0.0, absorberLambda = 0.0;
  for (const LayerSpec& spec : sequence) {
    if (spec.type == "absorber") {
      // absorbers are collected into the calorimeter layer of the next detector layer
      absorberThickness += spec.thickness;
      absorberX0 += spec.thickness / spec.matObj.radLength();
      absorberLambda += spec.thickness / spec.matObj.intLength();
      distance += spec.thickness;
      continue;
    }
    dd4hep::rec::LayeredCalorimeterData::Layer layer;
    layer.distance = layerStart;
    layer.absorberThickness = absorberThickness;
    layer.cellSize0 = cellSize0;
    layer.cellSize1 = cellSize1;
    // chamber centred in the first row of the detector layer (numRows rows)
    double innerThickness = absorberThickness + spec.thickness / (2.0 * numRows) - chamberHalfThickness;
    double innerX0 = absorberX0, innerLambda = absorberLambda, outerX0 = 0.0, outerLambda = 0.0;
    bool sensitiveFound = false;
    for (const ChamberSlice& slice : slices) {
      if (sensitiveFound) {
        outerX0 += slice.thickness / slice.material.radLength();
        outerLambda += slice.thickness / slice.material.intLength();
      } else if (slice.sensitive) {
        // half of the sensitive slice in front of its middle, half behind
        innerThickness += slice.thickness / 2.0;
        innerX0 += slice.thickness / (2.0 * slice.material.radLength());
        innerLambda += slice.thickness / (2.0 * slice.material.intLength());
        outerX0 += slice.thickness / (2.0 * slice.material.radLength());
        outerLambda += slice.thickness / (2.0 * slice.material.intLength());
        layer.sensitive_thickness = slice.thickness;
        sensitiveFound = true;
      } else {
        innerThickness += slice.thickness;
        innerX0 += slice.thickness / slice.material.radLength();
        innerLambda += slice.thickness / slice.material.intLength();
      }
    }
    layer.inner_thickness = innerThickness;
    layer.outer_thickness = absorberThickness + spec.thickness - innerThickness;
    layer.inner_nRadiationLengths = innerX0;
    layer.inner_nInteractionLengths = innerLambda;
    layer.outer_nRadiationLengths = outerX0;
    layer.outer_nInteractionLengths = outerLambda;
    caloData->layers.push_back(layer);

    distance += spec.thickness;
    layerStart = distance;
    absorberThickness = 0.0;
    absorberX0 = 0.0;
    absorberLambda = 0.0;
  }
  return caloData;
}

// Read the <layer> sequence of <Barrel> or <Endcap> in document order. A <layers repeat="N"> group is read N times,
// repeat="N" on a <layer> repeats that layer. The detector layer thickness is set later by the caller.
static void readLayerSequence(dd4hep::Detector& lcdd, dd4hep::xml::Handle_t parent, std::vector<LayerSpec>& sequence) {
  for (xml_coll_t childIt(parent, _U(star)); childIt; ++childIt) {
    xml_comp_t child(childIt);
    std::string tag = child.tag();
    if (tag != "layer" && tag != "layers")
      continue;
    int repeat = child.hasAttr(_Unicode(repeat)) ? child.attr<int>(_Unicode(repeat)) : 1;
    for (int copy = 0; copy < repeat; ++copy) {
      if (tag == "layers") {
        readLayerSequence(lcdd, child, sequence);
        continue;
      }
      LayerSpec spec;
      spec.type = child.attr<std::string>("type");
      if (spec.type == "radiator")
        spec.type = "absorber"; // old name, still accepted
      spec.thickness = 0.0;
      if (spec.type == "absorber") {
        spec.thickness = child.attr<double>("thickness");
        spec.matObj = lcdd.material(child.attr<std::string>("material"));
      } else if (spec.type != "detector") {
        throw std::runtime_error("muonSystem_o1_v02: layer type must be 'detector' or 'absorber'");
      }
      sequence.push_back(spec);
    }
  }
}

// One chamber volume (envelope + slices), shared by all chambers of the same size
struct SharedChamber {
  dd4hep::Volume volume;
  std::vector<dd4hep::PlacedVolume> sensitiveSlices; // placements of the sensitive slices, for their DetElements
};

// Chamber of half sizes (dimensions.x, halfY, halfZ): built at the first request, then reused
static const SharedChamber& getSharedChamber(std::map<std::pair<double, double>, SharedChamber>& sharedChambers,
                                             dd4hep::Detector& lcdd, dd4hep::xml::Handle_t xmlElement,
                                             dd4hep::SensitiveDetector sensDet, double halfY, double halfZ) {
  std::pair<double, double> key(halfY, halfZ);
  auto found = sharedChambers.find(key);
  if (found != sharedChambers.end())
    return found->second;

  dd4hep::xml::DetElement xmlDet = static_cast<dd4hep::xml::DetElement>(xmlElement);
  xml_comp_t dimensions(xmlDet.dimensions());
  std::string chamberName = xmlDet.nameStr() + "-Chamber" + std::to_string(sharedChambers.size());
  SharedChamber& chamber = sharedChambers[key];
  dd4hep::Box envelope(dimensions.x(), halfY, halfZ);
  chamber.volume = dd4hep::Volume(chamberName, envelope, lcdd.material(dimensions.materialStr()));
  chamber.volume.setVisAttributes(lcdd, xmlDet.visStr());

  // slices along x, from the face closest to the IP outwards
  double sliceXOffset = -dimensions.x();
  int sensitiveSliceIndex = 0;
  unsigned sliceIdx = 0;
  for (xml_coll_t sliceIt(xmlElement, _Unicode(slice)); sliceIt; ++sliceIt) {
    xml_comp_t sliceDet(sliceIt);
    dd4hep::Box sliceShape(sliceDet.x(), halfY, halfZ);
    std::string sliceName = dd4hep::xml::_toString(sliceIdx, "slice%d");
    dd4hep::Volume sliceVolume(sliceName, sliceShape, lcdd.material(sliceDet.attr<std::string>("material")));
    dd4hep::PlacedVolume slicePV =
        chamber.volume.placeVolume(sliceVolume, dd4hep::Position(sliceXOffset + sliceDet.x(), 0.0, 0.0));
    if (sliceDet.hasAttr(_U(vis)))
      sliceVolume.setVisAttributes(lcdd, sliceDet.visStr());
    if (sliceDet.hasAttr(_U(sensitive)) && sliceDet.isSensitive()) {
      sliceVolume.setSensitiveDetector(sensDet);
      slicePV.addPhysVolID("slice", sensitiveSliceIndex);
      chamber.sensitiveSlices.push_back(slicePV);
      ++sensitiveSliceIndex;
    }
    sliceXOffset += 2.0 * sliceDet.x();
    ++sliceIdx;
  }
  return chamber;
}

// ---------------------------------------------------------------------------
static dd4hep::Ref_t createmuonSystem_o1_v02(dd4hep::Detector& lcdd, dd4hep::xml::Handle_t xmlElement,
                                             dd4hep::SensitiveDetector sensDet) {
  // Hit type from <sensitive type="..."/>: tracker (default, muon chambers) or calorimeter
  std::string sensitiveType = "tracker";
  if (xmlElement.hasChild(_U(sensitive))) {
    xml_comp_t sensitiveXml = xmlElement.child(_U(sensitive));
    sensitiveType = sensitiveXml.typeStr();
  }
  if (sensitiveType != "tracker" && sensitiveType != "calorimeter")
    throw std::runtime_error("muonSystem_o1_v02: sensitive type must be 'tracker' or 'calorimeter'");
  sensDet.setType(sensitiveType);

  dd4hep::xml::DetElement xmlDet = static_cast<dd4hep::xml::DetElement>(xmlElement);
  std::string name = xmlDet.nameStr();
  dd4hep::DetElement detElement(name, xmlDet.id());
  dd4hep::xml::setDetectorTypeFlag(xmlElement, detElement);
  dd4hep::Material mat = lcdd.material("Air");
  dd4hep::Volume experimentalHall = lcdd.pickMotherVolume(detElement);

  xml_comp_t dimensions(xmlDet.dimensions());

  // -------------------------------------------------------------------------
  //  General parameters
  // -------------------------------------------------------------------------
  auto generalParameters = xmlElement.child(_Unicode(generalParameters));
  int numSides = generalParameters.attr<int>("numSides");
  double overlapY = generalParameters.attr<double>("overlapY");
  double overlapZ = generalParameters.attr<double>("overlapZ");
  double clearance = generalParameters.attr<double>("clearance");
  // flatChambers: neighbouring chambers do not overlap, so no tilts and one row per barrel detector layer
  bool flatChambers = (overlapY <= 0.0 && overlapZ <= 0.0);
  // layeredCalorimeterData: attach the DDRec layer description (default true)
  bool addLayeredCalorimeterData = !generalParameters.hasAttr(_Unicode(layeredCalorimeterData)) ||
                                   generalParameters.attr<bool>(_Unicode(layeredCalorimeterData));

  // chamber slices and cell sizes, for the LayeredCalorimeterData
  std::vector<ChamberSlice> chamberSlices;
  for (xml_coll_t sliceIt(xmlElement, _Unicode(slice)); sliceIt; ++sliceIt) {
    xml_comp_t sliceXml(sliceIt);
    bool isSensitiveSlice = sliceXml.hasAttr(_U(sensitive)) && sliceXml.isSensitive();
    chamberSlices.push_back({lcdd.material(sliceXml.materialStr()), 2.0 * sliceXml.x(), isSensitiveSlice});
  }
  double cellSize0 = 0.0, cellSize1 = 0.0;
  if (sensDet.isValid() && sensDet.readout().isValid() && sensDet.readout().segmentation().isValid()) {
    // grid YZ: {size y, size z}; cellSize0 is along the beam (barrel chamber z)
    std::vector<double> cellDimensions = sensDet.readout().segmentation().segmentation()->cellDimensions(0);
    if (cellDimensions.size() >= 2) {
      cellSize0 = cellDimensions[1];
      cellSize1 = cellDimensions[0];
    }
  }

  // shapeAngle: angle of one polygon side (degrees); halfShapeAngle_radians: half of it (radians)
  double shapeAngle = 360.0 / numSides;
  double halfShapeAngle_radians = M_PI / numSides;
  double angle_clearance = 0.0;

  // -------------------------------------------------------------------------
  //  Barrel parameters
  // -------------------------------------------------------------------------
  auto BarrelXML = xmlElement.child(_Unicode(Barrel));
  double radius = BarrelXML.attr<double>("rmin");
  double barrelLength = BarrelXML.attr<double>("length");

  // read the layer sequence (repeats expanded) and count detector layers so we can compute detectorVolumeThickness
  std::vector<LayerSpec> barrelSeq;
  readLayerSequence(lcdd, BarrelXML, barrelSeq);
  int numBarrelDetectorLayers = 0;
  for (const LayerSpec& spec : barrelSeq) {
    if (spec.type == "detector") {
      ++numBarrelDetectorLayers;
    }
  }

  // -------------------------------------------------------------------------
  //  Chamber / detector-layer geometry
  // -------------------------------------------------------------------------
  double sideLengthEstimate = 2.0 * radius * std::tan(halfShapeAngle_radians);
  double chamberAngle_rad = std::atan(dimensions.x() / dimensions.y());
  double rectangleThickness = (2.0 * dimensions.y()) * std::sin(chamberAngle_rad) +
                              (2.0 * dimensions.x()) * std::cos(chamberAngle_rad) + 1.2 * clearance;
  double rectangleAngle_rad = std::atan(rectangleThickness / dimensions.z());
  double detectorVolumeThickness, endcapDetectorEnvZ;
  // shortSides: a side is shorter than one chamber (single barrel layer): thicker layers, 4 endcap z slots
  bool shortSides = !flatChambers && (sideLengthEstimate <= (2.0 * dimensions.y())) && (numBarrelDetectorLayers == 1);
  if (shortSides) {
    detectorVolumeThickness = rectangleThickness * 1.33;
    endcapDetectorEnvZ = 2.0 * detectorVolumeThickness;
  } else {
    detectorVolumeThickness =
        (2.0 * dimensions.z()) * std::sin(rectangleAngle_rad) + rectangleThickness * std::cos(rectangleAngle_rad);
    endcapDetectorEnvZ = detectorVolumeThickness;
  }
  if (flatChambers) {
    // one row = chamber + clearance; a detector layer holds 2 rows (even and odd sides)
    detectorVolumeThickness = 2.0 * dimensions.x() + clearance;
    endcapDetectorEnvZ = detectorVolumeThickness;
  }

  // -------------------------------------------------------------------------
  //  Parse Barrel layer sequence
  // -------------------------------------------------------------------------
  // rows per barrel detector layer: 2 (even and odd sides, muon chambers) or 1 (flat chambers)
  int numBarrelRows = flatChambers ? 1 : 2;
  for (LayerSpec& s : barrelSeq) {
    if (s.type == "detector")
      s.thickness = numBarrelRows * detectorVolumeThickness;
  }

  // Pre-compute per-entry detector index (used for physVolID "layer")
  std::vector<int> barrelDetIdx(barrelSeq.size(), -1);
  {
    int dIdx = 0;
    for (int i = 0; i < (int)barrelSeq.size(); ++i)
      if (barrelSeq[i].type == "detector")
        barrelDetIdx[i] = dIdx++;
  }

  // Cumulative radial positions and locate last detector layer
  double totalBarrelThickness = 0.0;
  double lastDetLayerRMin = radius;
  double lastDetLayerRMax = radius;
  {
    double cur = radius;
    for (int i = 0; i < (int)barrelSeq.size(); ++i) {
      if (barrelSeq[i].type == "detector") {
        lastDetLayerRMin = cur;
        lastDetLayerRMax = cur + barrelSeq[i].thickness;
      }
      cur += barrelSeq[i].thickness;
    }
    totalBarrelThickness = cur - radius;
  }
  double barrelRMax = radius + totalBarrelThickness;

  // -------------------------------------------------------------------------
  //  Parse Endcap layer sequence
  // -------------------------------------------------------------------------
  auto EndcapXML = xmlElement.child(_Unicode(Endcap));
  double endcapDetectorLayerInnerRadius = EndcapXML.attr<double>("rmin");
  double endcapZOffset = EndcapXML.attr<double>("z_offset");

  std::vector<LayerSpec> endcapSeq;
  readLayerSequence(lcdd, EndcapXML, endcapSeq);
  int numEndcapDetectorLayers = 0;
  for (LayerSpec& s : endcapSeq) {
    if (s.type == "detector") {
      s.thickness = 2.0 * endcapDetectorEnvZ;
      ++numEndcapDetectorLayers;
    }
  }

  // Pre-compute per-entry detector index for endcap
  std::vector<int> endcapDetIdx(endcapSeq.size(), -1);
  {
    int dIdx = 0;
    for (int i = 0; i < (int)endcapSeq.size(); ++i)
      if (endcapSeq[i].type == "detector")
        endcapDetIdx[i] = dIdx++;
  }

  double EndcaptotalLength = 0.0;
  for (const auto& s : endcapSeq)
    EndcaptotalLength += s.thickness;

  double barreltotalLength = barrelLength + 2.0 * EndcaptotalLength;
  double endcapOffset = endcapZOffset + EndcaptotalLength / 2.0;

  // Endcap outer radius = inner edge of last barrel detector layer (enclosed by it)
  double endcapDetectorLayerOuterRadius = lastDetLayerRMin;
  double endcapAbsorberLayerInnerRadius = endcapDetectorLayerInnerRadius;
  double endcapAbsorberLayerOuterRadius = endcapDetectorLayerOuterRadius;

  // Endcap shape helpers (same as o1)
  double endcapDetectorSideLength =
      (2.0 * (endcapDetectorLayerInnerRadius + 2.0 * dimensions.y()) * std::tan(halfShapeAngle_radians)) +
      2.0 * clearance;
  double endcapDetectorSideTrapLength =
      (2.0 * endcapDetectorLayerOuterRadius * std::tan(halfShapeAngle_radians)) + 2.0 * clearance;
  double endcapDetectorSideTrapYLength =
      endcapDetectorLayerOuterRadius - 2.0 * dimensions.z() - endcapDetectorLayerInnerRadius;
  double endcapDetectorSideBoxLength = 2.0 * endcapDetectorLayerOuterRadius * std::tan(halfShapeAngle_radians);
  double endcapDetectorSideBoxYLength = 2.0 * dimensions.z();

  double endcapAbsorberSideLength = 2.0 * endcapAbsorberLayerInnerRadius * std::tan(halfShapeAngle_radians);
  double endcapAbsorberSideLength2 = 2.0 * endcapAbsorberLayerOuterRadius * std::tan(halfShapeAngle_radians);

  double endcapDetectorYLength = endcapDetectorLayerOuterRadius - endcapDetectorLayerInnerRadius;
  double endcapYLength = endcapAbsorberLayerOuterRadius - endcapAbsorberLayerInnerRadius;
  double endcapRemainderZ =
      std::fmod((endcapDetectorYLength - 2.0 * clearance), (2.0 * dimensions.z() - overlapZ)) / (2.0 * dimensions.z()) -
      (2.0 * clearance / dimensions.z());

  int barrelIdCounter = 1;
  int endcapIdCounter = 1;
  // chamber volumes shared by all chambers of the same size (key: half y, half z)
  std::map<std::pair<double, double>, SharedChamber> sharedChambers;

  // -------------------------------------------------------------------------
  //  System envelope
  // -------------------------------------------------------------------------
  dd4hep::PolyhedraRegular BarrelEnv(numSides, radius, barrelRMax, barreltotalLength);
  dd4hep::PolyhedraRegular EndcapEnv(numSides, endcapDetectorLayerInnerRadius, endcapDetectorLayerOuterRadius,
                                     EndcaptotalLength);

  dd4hep::Position unionPos(0.0, 0.0, endcapOffset);
  dd4hep::Position unionPos2(0.0, 0.0, -endcapOffset);

  dd4hep::UnionSolid barrelAndPositiveEndcap(BarrelEnv, EndcapEnv, unionPos);
  dd4hep::UnionSolid systemEnvelope(barrelAndPositiveEndcap, EndcapEnv, unionPos2);
  dd4hep::Volume detectorVolume(name, systemEnvelope, mat);

  dd4hep::Position detectorTrans(0., 0., 0.);
  dd4hep::PlacedVolume detectorPhys = experimentalHall.placeVolume(
      detectorVolume, dd4hep::Transform3D(dd4hep::RotationZ(halfShapeAngle_radians), detectorTrans));
  detectorPhys.addPhysVolID("system", xmlDet.id());
  detElement.setPlacement(detectorPhys);
  detectorVolume.setVisAttributes(lcdd.visAttributes("no_vis"));

  // -------------------------------------------------------------------------
  //  BARREL volume
  // -------------------------------------------------------------------------
  // The last detector layer is longer (barreltotalLength): it also covers the endcaps
  dd4hep::PolyhedraRegular BarrelEnvBase(numSides, radius, barrelRMax, barrelLength);
  dd4hep::PolyhedraRegular BarrelLastDetExt(numSides, lastDetLayerRMin, lastDetLayerRMax, barreltotalLength);

  std::string barrelName = name + "-Barrel" + std::to_string(0);
  dd4hep::UnionSolid barrelUnion(BarrelEnvBase, BarrelLastDetExt);
  dd4hep::Volume BarrelVolume(barrelName, barrelUnion, mat);

  dd4hep::PlacedVolume barrelPhys = detectorVolume.placeVolume(BarrelVolume);
  barrelPhys.addPhysVolID("type", 0);
  dd4hep::DetElement BarrelDE(detElement, name + "-BarrelDE", 0);
  BarrelDE.setPlacement(barrelPhys);
  BarrelVolume.setVisAttributes(lcdd.visAttributes("no_vis"));
  if (addLayeredCalorimeterData)
    BarrelDE.addExtension<dd4hep::rec::LayeredCalorimeterData>(makeLayeredCalorimeterData(
        dd4hep::rec::LayeredCalorimeterData::BarrelLayout, barrelSeq, radius, chamberSlices, dimensions.x(),
        numBarrelRows, radius, barrelRMax, 0.0, barrelLength / 2.0, numSides, cellSize0, cellSize1));

  // -------------------------------------------------------------------------
  //  BARREL — unified sequence loop (detector layers + absorbers)
  // -------------------------------------------------------------------------
  double currentRMin = radius;
  for (int seqIdx = 0; seqIdx < (int)barrelSeq.size(); ++seqIdx) {
    const auto& spec = barrelSeq[seqIdx];
    double layerRMin = currentRMin;
    double layerRMax = layerRMin + spec.thickness;
    currentRMin = layerRMax;

    // ---- DETECTOR LAYER ------------------------------------------------
    if (spec.type == "detector") {
      int numBarrelLayer = barrelDetIdx[seqIdx];
      // The last detector layer also covers both endcaps (assumes Endcap z_offset = Barrel length / 2)
      bool isLastDetLayer = (std::abs(layerRMax - lastDetLayerRMax) < 1e-6);
      double barrelLayerLength = isLastDetLayer ? barreltotalLength : barrelLength;
      double barrelLayerRMid = (layerRMin + layerRMax) / 2.0;

      dd4hep::PolyhedraRegular BarrelDetectorLayer(numSides, layerRMin, layerRMax, barrelLayerLength);
      std::string barrelDetectorName = name + "-BarrelDetectorLayer" + std::to_string(numBarrelLayer + 1);
      dd4hep::Volume BarrelDetectorLayerVolume(barrelDetectorName, BarrelDetectorLayer, mat);

      double sideLength = 2.0 * (barrelLayerRMid - detectorVolumeThickness / 2.0) * std::tan(halfShapeAngle_radians);
      double sideLength2 = 2.0 * (barrelLayerRMid + detectorVolumeThickness / 2.0) * std::tan(halfShapeAngle_radians);
      double sideEnvX = detectorVolumeThickness / 2.0;
      double sideEnvY = sideLength / 2.0 + clearance;
      double sideEnvY2 = sideLength2 / 2.0 + clearance;
      double sideEnvZ = barrelLayerLength / 2.0;
      double remainderZ =
          std::fmod((barrelLayerLength - 2.0 * clearance), (2.0 * dimensions.z() - overlapZ)) / (2.0 * dimensions.z()) -
          (2.0 * clearance / dimensions.z());

      dd4hep::PlacedVolume detectorLayerPhys = BarrelVolume.placeVolume(BarrelDetectorLayerVolume);
      detectorLayerPhys.addPhysVolID("layer", numBarrelLayer);
      dd4hep::DetElement BarrelDetectorLayerDE(
          BarrelDE, name + "-Barrel_DetectorLayerDE_" + std::to_string(numBarrelLayer + 1), numBarrelLayer + 1);
      BarrelDetectorLayerDE.setPlacement(detectorLayerPhys);
      BarrelDetectorLayerVolume.setVisAttributes(lcdd.visAttributes("no_vis"));

      // ---- Sides --------------------------------------------------------
      for (int side = 0; side < numSides; ++side) {
        // sideID = 100 * (position in the sequence) + side (from 1), e.g. 302; DetElement ID only
        int sideID = (seqIdx + 1) * 100 + (side + 1);

        // Muon chambers: even sides on the inner half of the layer, odd sides on the outer half (neighbours overlap
        // at corners). Flat chambers: one row; a side ends where its neighbours' inner faces meet (no overlap)
        double sideRadius;
        double sideHalfY;
        if (flatChambers) {
          sideRadius = barrelLayerRMid;
          sideHalfY = layerRMin * std::tan(halfShapeAngle_radians) - clearance;
        } else if (side % 2 == 0) {
          sideRadius = barrelLayerRMid - detectorVolumeThickness / 2.0;
          sideHalfY = sideEnvY;
        } else {
          sideRadius = barrelLayerRMid + detectorVolumeThickness / 2.0;
          sideHalfY = sideEnvY2;
        }
        dd4hep::Box sideEnvelope(sideEnvX, sideHalfY, sideEnvZ);
        std::string sideName = dd4hep::xml::_toString(sideID, "side%d");
        dd4hep::Volume sideVol(sideName, sideEnvelope, mat);

        double angle_degrees = shapeAngle * side;
        double angle_radians = angle_degrees * M_PI / 180.0;
        double sideXOffset = sideRadius * std::cos(angle_radians + halfShapeAngle_radians);
        double sideYOffset = sideRadius * std::sin(angle_radians + halfShapeAngle_radians);

        dd4hep::RotationZ sideRotationZ(angle_radians + halfShapeAngle_radians + angle_clearance);
        dd4hep::Rotation3D sideRotation = dd4hep::Rotation3D(sideRotationZ);

        dd4hep::Position sideTrans(sideXOffset, sideYOffset, 0.0);
        dd4hep::PlacedVolume sidePhys =
            BarrelDetectorLayerVolume.placeVolume(sideVol, dd4hep::Transform3D(sideRotation, sideTrans));
        dd4hep::DetElement sideDE(BarrelDetectorLayerDE, sideName + "DE", sideID);
        sideDE.setPlacement(sidePhys);
        sideVol.setVisAttributes(lcdd, xmlDet.visStr());

        // ---- Rectangles -------------------------------------------------
        // Rectangle = one row of chambers along z, tilted (yRotation) so that overlapping rows do not touch
        int numRectangles = (int)(barrelLayerLength / (2.0 * dimensions.z() - overlapZ));
        for (int rectangle = 0; rectangle <= numRectangles; ++rectangle) {
          double rectangleEnvY = sideHalfY;
          double rectangleEnvZ = (rectangle == numRectangles) ? (remainderZ * dimensions.z() + clearance / 4.0)
                                                              : (dimensions.z() + clearance / 2.0);
          double rectangleEnvX = (rectangleEnvY <= dimensions.y()) ? dimensions.x() : detectorVolumeThickness / 4.5;
          if (flatChambers)
            rectangleEnvX = dimensions.x();

          dd4hep::Box rectangleEnvelope(rectangleEnvX, rectangleEnvY, rectangleEnvZ);
          std::string rectangleEnvelopeName = (rectangle == numRectangles)
                                                  ? dd4hep::xml::_toString(rectangle, "rectangleRemainderEnvelope%d")
                                                  : dd4hep::xml::_toString(rectangle, "rectangleEnvelope%d");
          dd4hep::Volume rectangleEnvVol(rectangleEnvelopeName, rectangleEnvelope, mat);

          double rectangleEnvZPos, rectangleRemainderEnvXPos;
          if (rectangle == numRectangles) {
            rectangleRemainderEnvXPos = flatChambers ? 0.0 : sideEnvX / 2.0;
            rectangleEnvZPos = barrelLayerLength / 2.0 - (remainderZ * dimensions.z()) -
                               (rectangle * (2.0 * dimensions.z() - overlapZ)) - clearance;
          } else {
            rectangleRemainderEnvXPos = 0.0;
            rectangleEnvZPos =
                barrelLayerLength / 2.0 - dimensions.z() - (rectangle * (2.0 * dimensions.z() - overlapZ)) - clearance;
          }

          double yRotation = flatChambers ? 0.0 : std::atan(rectangleEnvX / (rectangleEnvZ - 2.0 * overlapZ));
          dd4hep::RotationY rotationY(yRotation);
          // a very short last rectangle (< 1/10 of a full one) takes the tilt of a full rectangle (as in v01)
          double fullRectangleEnvZ = dimensions.z() + clearance / 2.0;
          double yRemainderRotation = yRotation;
          if (!flatChambers && rectangleEnvZ <= fullRectangleEnvZ / 10.0)
            yRemainderRotation = std::atan(rectangleEnvX / (fullRectangleEnvZ - 2.0 * overlapZ));
          dd4hep::RotationY remainderRotationY(yRemainderRotation);

          dd4hep::Position rectangleEnvelopeTrans;
          if (rectangle == numRectangles) {
            rectangleEnvelopeTrans = (rectangleEnvZ <= (dimensions.z() + clearance / 2.0) / 10.0)
                                         ? dd4hep::Position(rectangleRemainderEnvXPos, 0.0, rectangleEnvZPos)
                                         : dd4hep::Position(0.0, 0.0, rectangleEnvZPos);
          } else {
            rectangleEnvelopeTrans = dd4hep::Position(0.0, 0.0, rectangleEnvZPos);
          }

          dd4hep::PlacedVolume rectangleEnvelopePhys;
          if (rectangle == numRectangles) {
            rectangleEnvelopePhys =
                sideVol.placeVolume(rectangleEnvVol, dd4hep::Transform3D(remainderRotationY, rectangleEnvelopeTrans));
          } else {
            rectangleEnvelopePhys =
                sideVol.placeVolume(rectangleEnvVol, dd4hep::Transform3D(rotationY, rectangleEnvelopeTrans));
          }
          dd4hep::DetElement rectangleEnvelopeDE(sideDE, rectangleEnvelopeName + "DE", rectangle);
          rectangleEnvelopeDE.setPlacement(rectangleEnvelopePhys);
          rectangleEnvVol.setVisAttributes(lcdd, xmlDet.visStr());

          // ---- Chambers -------------------------------------------------
          int numChambersInRectangle =
              (rectangleEnvY <= dimensions.y()) ? 0 : (int)(2.0 * rectangleEnvY / (2.0 * dimensions.y() - overlapY));

          for (int chamberIndex = 0; chamberIndex <= numChambersInRectangle; ++chamberIndex) {
            std::stringstream bns;
            bns << "-MuRWELL_Barrel_" << barrelIdCounter++;
            std::string BarrelChamberName = name + bns.str();

            double rectangleRemainderY, rectangleRemainderREnvYPos;
            if (numChambersInRectangle == 0) {
              rectangleRemainderY =
                  std::abs(std::fmod((2.0 * rectangleEnvY - clearance), (2.0 * dimensions.y() - clearance))) /
                  (2.0 * dimensions.y());
              rectangleRemainderREnvYPos = (chamberIndex * 2.0 * dimensions.y()) - (overlapY * chamberIndex) +
                                           dimensions.y_offset() - rectangleEnvY +
                                           rectangleRemainderY * dimensions.y() + clearance / 20.0;
            } else {
              rectangleRemainderY = std::fmod(2.0 * (rectangleEnvY - clearance), (2.0 * dimensions.y() - overlapY)) /
                                    (2.0 * dimensions.y());
              rectangleRemainderREnvYPos = (chamberIndex * 2.0 * dimensions.y()) - (overlapY * chamberIndex) +
                                           dimensions.y_offset() - rectangleEnvY +
                                           rectangleRemainderY * dimensions.y() + 1.5 * clearance;
            }

            double chamberHalfZ = (rectangle == numRectangles) ? remainderZ * dimensions.z() : dimensions.z();

            double envYPos = (chamberIndex * 2.0 * dimensions.y()) - (overlapY * chamberIndex) + dimensions.y_offset() -
                             rectangleEnvY + dimensions.y() + clearance / 20.0;

            double zRotation = 0.0, rectangleRemainderZRotation = 0.0;
            if (numChambersInRectangle != 0 && !flatChambers) {
              zRotation = std::atan(dimensions.x() / (dimensions.y() - 2.0 * overlapY));
              rectangleRemainderZRotation =
                  std::atan(dimensions.x() / (rectangleRemainderY * dimensions.y() - overlapY * 1.5));
            }
            dd4hep::RotationZ chamberRotation(zRotation);
            dd4hep::RotationZ rectangleRemainderRotationZ(rectangleRemainderZRotation);

            if (chamberIndex == numChambersInRectangle) {
              // --- Remainder chamber ---
              const SharedChamber& chamber = getSharedChamber(sharedChambers, lcdd, xmlElement, sensDet,
                                                              rectangleRemainderY * dimensions.y(), chamberHalfZ);
              dd4hep::PlacedVolume rrmPhys = rectangleEnvVol.placeVolume(
                  chamber.volume,
                  dd4hep::Transform3D(rectangleRemainderRotationZ,
                                      dd4hep::Position(dimensions.x_offset(), rectangleRemainderREnvYPos, 0.0)));
              rrmPhys.addPhysVolID("chamber", barrelIdCounter);
              dd4hep::DetElement rrmDE(rectangleEnvelopeDE, BarrelChamberName, barrelIdCounter);
              rrmDE.setPlacement(rrmPhys);

              // one DetElement per sensitive slice of this chamber placement
              for (int sensitiveSliceIndex = 0; sensitiveSliceIndex < (int)chamber.sensitiveSlices.size();
                   ++sensitiveSliceIndex) {
                dd4hep::DetElement sliceDE(rrmDE, "slice_" + std::to_string(sensitiveSliceIndex), sensitiveSliceIndex);
                sliceDE.setPlacement(chamber.sensitiveSlices[sensitiveSliceIndex]);
              }

            } else {
              // --- Full chamber ---
              const SharedChamber& chamber =
                  getSharedChamber(sharedChambers, lcdd, xmlElement, sensDet, dimensions.y(), chamberHalfZ);
              dd4hep::PlacedVolume envPhys = rectangleEnvVol.placeVolume(
                  chamber.volume,
                  dd4hep::Transform3D(chamberRotation, dd4hep::Position(dimensions.x_offset(), envYPos, 0.0)));
              envPhys.addPhysVolID("chamber", barrelIdCounter);
              dd4hep::DetElement envDE(rectangleEnvelopeDE, BarrelChamberName, barrelIdCounter);
              envDE.setPlacement(envPhys);

              // one DetElement per sensitive slice of this chamber placement
              for (int sensitiveSliceIndex = 0; sensitiveSliceIndex < (int)chamber.sensitiveSlices.size();
                   ++sensitiveSliceIndex) {
                dd4hep::DetElement sliceDE(envDE, "slice_" + std::to_string(sensitiveSliceIndex), sensitiveSliceIndex);
                sliceDE.setPlacement(chamber.sensitiveSlices[sensitiveSliceIndex]);
              }
            }
          } // chamberIndex
        } // rectangle
      } // side

      // ---- ABSORBER LAYER ------------------------------------------------
    } else {
      double layerRMid = (layerRMin + layerRMax) / 2.0;
      double barrelAbsorberSideLength = 2.0 * (layerRMid - spec.thickness / 2.0) * std::tan(halfShapeAngle_radians);
      double barrelAbsorberSideLength2 = 2.0 * (layerRMid + spec.thickness / 2.0) * std::tan(halfShapeAngle_radians);

      dd4hep::PolyhedraRegular BarrelAbsorberLayer(numSides, layerRMin, layerRMax, barrelLength);
      std::string barrelAbsorberEnvName = name + "-BarrelAbsorberLayer" + std::to_string(seqIdx + 1);
      dd4hep::Volume BarrelAbsorberLayerVolume(barrelAbsorberEnvName, BarrelAbsorberLayer, mat);
      dd4hep::PlacedVolume absorberLayerPhys = BarrelVolume.placeVolume(BarrelAbsorberLayerVolume);
      int absorberLayerDE_id = seqIdx + 1;
      dd4hep::DetElement BarrelAbsorberLayerDE(BarrelDE, barrelAbsorberEnvName + "DE", absorberLayerDE_id);
      BarrelAbsorberLayerDE.setPlacement(absorberLayerPhys);
      BarrelAbsorberLayerVolume.setVisAttributes(lcdd.visAttributes("no_vis"));

      // one iron trapezoid per side, placed directly in the absorber layer
      for (int side = 0; side < numSides; ++side) {
        // same numbering as the barrel detector sides: 100 * (position in the sequence) + side number
        int sideID = (seqIdx + 1) * 100 + (side + 1);

        double angle_degrees = shapeAngle * side;
        double angle_radians = angle_degrees * M_PI / 180.0;
        double bRXOffset = layerRMid * std::cos(angle_radians + halfShapeAngle_radians);
        double bRYOffset = layerRMid * std::sin(angle_radians + halfShapeAngle_radians);

        dd4hep::RotationZ bRRotZ(angle_radians + halfShapeAngle_radians);
        dd4hep::RotationY bRRotY(90.0 * dd4hep::degree);
        dd4hep::Rotation3D bRRot = bRRotZ * bRRotY;

        dd4hep::Trapezoid barrelAbsorber(barrelLength / 2.0, barrelLength / 2.0, barrelAbsorberSideLength / 2.0,
                                         barrelAbsorberSideLength2 / 2.0, spec.thickness / 2.0);
        std::string barrelAbsorberName = dd4hep::xml::_toString(side, "barrelAbsorber%d");
        dd4hep::Volume barrelAbsorberVol(barrelAbsorberName, barrelAbsorber, spec.matObj);
        dd4hep::PlacedVolume barrelAbsorberPhys = BarrelAbsorberLayerVolume.placeVolume(
            barrelAbsorberVol, dd4hep::Transform3D(bRRot, dd4hep::Position(bRXOffset, bRYOffset, 0.0)));
        dd4hep::DetElement barrelAbsorberDE(BarrelAbsorberLayerDE, barrelAbsorberName + "DE", sideID);
        barrelAbsorberDE.setPlacement(barrelAbsorberPhys);
        barrelAbsorberVol.setVisAttributes(lcdd.visAttributes("yoke_vis"));
      }
    }
  }

  // =========================================================================
  //  ENDCAP
  // =========================================================================
  int numSeq = (int)endcapSeq.size();

  for (int endcapType = -1; endcapType < 2; ++endcapType) {
    if (endcapType == 0)
      continue;

    std::string EndcapName = name + "-Endcap" + std::to_string(endcapType);
    dd4hep::Volume endcapVolume(EndcapName, EndcapEnv, mat);
    dd4hep::Position endcapTrans(0., 0., endcapType * endcapOffset);
    dd4hep::PlacedVolume endcapPhys = detectorVolume.placeVolume(endcapVolume, endcapTrans);
    endcapPhys.addPhysVolID("type", endcapType);
    dd4hep::DetElement EndcapDE(detElement, name + "EndcapDE_" + std::to_string(endcapType), endcapType);
    EndcapDE.setPlacement(endcapPhys);
    endcapVolume.setVisAttributes(lcdd.visAttributes("no_vis"));
    if (addLayeredCalorimeterData)
      EndcapDE.addExtension<dd4hep::rec::LayeredCalorimeterData>(makeLayeredCalorimeterData(
          dd4hep::rec::LayeredCalorimeterData::EndcapLayout, endcapSeq, endcapZOffset, chamberSlices, dimensions.x(), 2,
          endcapDetectorLayerInnerRadius, endcapDetectorLayerOuterRadius, endcapZOffset,
          endcapZOffset + EndcaptotalLength, numSides, cellSize0, cellSize1));

    // For negative endcap iterate sequence in reverse so layer-0 stays
    // closest to the IP in both endcaps (mirror symmetry around z=0).
    double currentZ = -EndcaptotalLength / 2.0;
    int endcapAbsorberLayerCounter = 0;

    for (int si = 0; si < numSeq; ++si) {
      int seqIdx = (endcapType == 1) ? si : (numSeq - 1 - si);
      const auto& spec = endcapSeq[seqIdx];
      double halfT = spec.thickness / 2.0;
      double layerZCenter = currentZ + halfT;
      currentZ += spec.thickness;

      // ---- ENDCAP DETECTOR LAYER ----------------------------------------
      if (spec.type == "detector") {
        // detector index of this sequence entry: layer 0 closest to the IP in both endcaps
        int numEndcapLayer = endcapDetIdx[seqIdx];

        dd4hep::PolyhedraRegular endcapDetectorEnvelope(numSides, endcapDetectorLayerInnerRadius,
                                                        endcapDetectorLayerOuterRadius, 2.0 * endcapDetectorEnvZ);
        std::string endcapDetectorEnvelopeName = name + "-EndcapDetectorLayer" + std::to_string(numEndcapLayer + 1);
        dd4hep::Volume endcapDetectorEnvVol(endcapDetectorEnvelopeName, endcapDetectorEnvelope, mat);

        int detElementID = numEndcapLayer + numEndcapDetectorLayers + 1;
        dd4hep::PlacedVolume endcapDetectorEnvelopePhys =
            endcapVolume.placeVolume(endcapDetectorEnvVol, dd4hep::Position(0., 0., layerZCenter));
        dd4hep::DetElement endcapDetectorEnvelopeDE(EndcapDE, endcapDetectorEnvelopeName + "DE", detElementID);
        endcapDetectorEnvelopeDE.setPlacement(endcapDetectorEnvelopePhys);
        endcapDetectorEnvelopePhys.addPhysVolID("layer", numEndcapLayer);
        endcapDetectorEnvVol.setVisAttributes(lcdd, xmlDet.visStr());

        // ---- Endcap sides -----------------------------------------------
        for (int side = 0; side < numSides; ++side) {
          // sideID = 100 * (endcap detector layer number, from 1) + (side number, from 1)
          int sideID = (numEndcapLayer + 1) * 100 + (side + 1);

          dd4hep::Trapezoid endcapDetectorSideTrap(detectorVolumeThickness / 2.0, detectorVolumeThickness / 2.0,
                                                   endcapDetectorSideLength / 2.0, endcapDetectorSideTrapLength / 2.0,
                                                   endcapDetectorSideTrapYLength / 2.0);
          dd4hep::Box endcapDetectorSideBox(detectorVolumeThickness / 2.0, endcapDetectorSideBoxLength / 2.0,
                                            endcapDetectorSideBoxYLength / 2.0);
          dd4hep::UnionSolid endcapDetectorSideEnvelope(endcapDetectorSideTrap, endcapDetectorSideBox,
                                                        dd4hep::Position(0., 0., endcapDetectorYLength / 2.0));

          std::string endcapDetectorSideEnvName = dd4hep::xml::_toString(sideID, "endcapDetectorSideEnv%d");
          dd4hep::Volume endcapDetectorSideEnvVol(endcapDetectorSideEnvName, endcapDetectorSideEnvelope, mat);

          double angle_degrees = shapeAngle * side;
          double angle_radians = angle_degrees * M_PI / 180.0;
          double endcapDetectorTrapCenterRadius =
              endcapDetectorLayerInnerRadius + (endcapDetectorSideTrapYLength / 2.0);
          double ecXOffset = endcapDetectorTrapCenterRadius * std::cos(angle_radians + halfShapeAngle_radians);
          double ecYOffset = endcapDetectorTrapCenterRadius * std::sin(angle_radians + halfShapeAngle_radians);

          dd4hep::RotationZ ecRotZ(angle_radians + halfShapeAngle_radians);
          dd4hep::Rotation3D ecRot(ecRotZ);

          // Overlapping neighbour sides are put at different z: 4 slots if a side is shorter than a chamber, else 2
          dd4hep::Position endcapDetectorSideEnvTrans;
          if (shortSides) {
            double z1 = -endcapDetectorEnvZ / 4.0;
            double z2 = -endcapDetectorEnvZ * 3.0 / 4.0;
            double z3 = endcapDetectorEnvZ / 4.0;
            double z4 = endcapDetectorEnvZ * 3.0 / 4.0;
            if (side % 4 == 0)
              endcapDetectorSideEnvTrans = dd4hep::Position(ecXOffset, ecYOffset, z1);
            else if (side % 4 == 1)
              endcapDetectorSideEnvTrans = dd4hep::Position(ecXOffset, ecYOffset, z2);
            else if (side % 4 == 2)
              endcapDetectorSideEnvTrans = dd4hep::Position(ecXOffset, ecYOffset, z3);
            else
              endcapDetectorSideEnvTrans = dd4hep::Position(ecXOffset, ecYOffset, z4);
          } else {
            double zPos = (side % 2 == 0) ? -endcapDetectorEnvZ / 2.0 : endcapDetectorEnvZ / 2.0;
            endcapDetectorSideEnvTrans = dd4hep::Position(ecXOffset, ecYOffset, zPos);
          }

          dd4hep::PlacedVolume endcapDetectorSideEnvPhys = endcapDetectorEnvVol.placeVolume(
              endcapDetectorSideEnvVol,
              dd4hep::Transform3D(ecRot * dd4hep::RotationY(90.0 * dd4hep::degree), endcapDetectorSideEnvTrans));
          dd4hep::DetElement endcapDetectorSideEnvDE(endcapDetectorEnvelopeDE, endcapDetectorSideEnvName + "DE",
                                                     sideID);
          endcapDetectorSideEnvDE.setPlacement(endcapDetectorSideEnvPhys);
          endcapDetectorSideEnvVol.setVisAttributes(lcdd, xmlDet.visStr());

          // ---- Endcap rectangles ----------------------------------------
          // Rows of chambers along the radius, narrower towards the beam (as in the barrel)
          int numRectangles = (int)(endcapDetectorYLength / (2.0 * dimensions.z() - overlapZ));
          for (int rectangle = 0; rectangle <= numRectangles; ++rectangle) {
            double rectangleEnvY = (endcapDetectorLayerOuterRadius - rectangle * (2.0 * dimensions.y() - overlapY)) *
                                   std::tan(halfShapeAngle_radians);
            double rectangleEnvZ;
            if (rectangle == numRectangles)
              rectangleEnvZ = endcapRemainderZ * dimensions.z() + clearance / 4.0;
            else
              rectangleEnvZ = dimensions.z() + clearance / 2.0;
            double rectangleEnvX = (rectangleEnvY <= dimensions.y()) ? dimensions.x() : detectorVolumeThickness / 4.5;
            if (flatChambers)
              rectangleEnvX = dimensions.x();

            std::string rectangleEnvelopeName = (rectangle == numRectangles)
                                                    ? dd4hep::xml::_toString(rectangle, "rectangleRemainderEnvelope%d")
                                                    : dd4hep::xml::_toString(rectangle, "rectangleEnvelope%d");
            dd4hep::Box rectangleEnvelope(rectangleEnvX, rectangleEnvY, rectangleEnvZ);
            dd4hep::Volume rectangleEnvVol(rectangleEnvelopeName, rectangleEnvelope, mat);

            double rectangleEnvZPos =
                (rectangle == numRectangles)
                    ? endcapDetectorYLength / 2.0 + ((1.0 - endcapRemainderZ) * dimensions.z()) -
                          (rectangle * (2.0 * dimensions.z() - overlapZ)) - clearance
                    : endcapDetectorYLength / 2.0 - (rectangle * (2.0 * dimensions.y() - overlapY)) - clearance;

            double yRotation = flatChambers ? 0.0 : std::atan(rectangleEnvX / (rectangleEnvZ - 2.0 * overlapY));
            dd4hep::PlacedVolume rectangleEnvelopePhys = endcapDetectorSideEnvVol.placeVolume(
                rectangleEnvVol,
                dd4hep::Transform3D(dd4hep::RotationY(yRotation), dd4hep::Position(0., 0., rectangleEnvZPos)));
            dd4hep::DetElement rectangleEnvelopeDE(endcapDetectorSideEnvDE, rectangleEnvelopeName + "DE", rectangle);
            rectangleEnvelopeDE.setPlacement(rectangleEnvelopePhys);
            rectangleEnvVol.setVisAttributes(lcdd, xmlDet.visStr());

            // ---- Endcap chambers ----------------------------------------
            int numChambersInRectangle =
                (rectangleEnvY <= dimensions.y()) ? 0 : (int)(2.0 * rectangleEnvY / (2.0 * dimensions.y() - overlapY));

            for (int chamberIndex = 0; chamberIndex <= numChambersInRectangle; ++chamberIndex) {
              std::stringstream ens;
              ens << "-MuRWELL_Endcap_" << endcapIdCounter++;
              std::string EndcapChamberName = name + ens.str();

              double rectangleRemainderY;
              if (numChambersInRectangle == 0)
                rectangleRemainderY =
                    std::abs(std::fmod((2.0 * rectangleEnvY - clearance), (2.0 * dimensions.y() - clearance))) /
                    (2.0 * dimensions.y());
              else
                rectangleRemainderY = std::fmod(2.0 * (rectangleEnvY - clearance), (2.0 * dimensions.y() - overlapY)) /
                                      (2.0 * dimensions.y());

              double chamberHalfZ = (rectangle == numRectangles) ? endcapRemainderZ * dimensions.z() : dimensions.z();

              double envYPos = (chamberIndex * 2.0 * dimensions.y()) - (overlapY * chamberIndex) +
                               dimensions.y_offset() - rectangleEnvY + dimensions.y() + clearance / 20.0;
              double rectangleRemainderREnvYPos = (chamberIndex * 2.0 * dimensions.y()) - (overlapY * chamberIndex) +
                                                  dimensions.y_offset() - rectangleEnvY +
                                                  rectangleRemainderY * dimensions.y() + clearance / 20.0;

              double zRotation = 0.0, rrmZRotation = 0.0;
              if (numChambersInRectangle != 0 && !flatChambers) {
                zRotation = std::atan(dimensions.x() / (dimensions.y() - 2.0 * overlapY));
                rrmZRotation = std::atan(dimensions.x() / (rectangleRemainderY * dimensions.y() - 2.0 * overlapY));
              }
              dd4hep::RotationZ chamberRotation(zRotation);
              dd4hep::RotationZ rrmRotationZ(rrmZRotation);

              if (chamberIndex == numChambersInRectangle) {
                // remainder chamber
                const SharedChamber& chamber = getSharedChamber(sharedChambers, lcdd, xmlElement, sensDet,
                                                                rectangleRemainderY * dimensions.y(), chamberHalfZ);
                dd4hep::PlacedVolume rrmPhys = rectangleEnvVol.placeVolume(
                    chamber.volume,
                    dd4hep::Transform3D(rrmRotationZ,
                                        dd4hep::Position(dimensions.x_offset(), rectangleRemainderREnvYPos, 0.0)));
                rrmPhys.addPhysVolID("chamber", endcapIdCounter);
                dd4hep::DetElement rrmDE(rectangleEnvelopeDE, EndcapChamberName, endcapIdCounter);
                rrmDE.setPlacement(rrmPhys);

                // one DetElement per sensitive slice of this chamber placement
                for (int sensitiveSliceIndex = 0; sensitiveSliceIndex < (int)chamber.sensitiveSlices.size();
                     ++sensitiveSliceIndex) {
                  dd4hep::DetElement sliceDE(rrmDE, "slice_" + std::to_string(sensitiveSliceIndex),
                                             sensitiveSliceIndex);
                  sliceDE.setPlacement(chamber.sensitiveSlices[sensitiveSliceIndex]);
                }

              } else {
                // full chamber
                const SharedChamber& chamber =
                    getSharedChamber(sharedChambers, lcdd, xmlElement, sensDet, dimensions.y(), chamberHalfZ);
                dd4hep::PlacedVolume envPhys = rectangleEnvVol.placeVolume(
                    chamber.volume,
                    dd4hep::Transform3D(chamberRotation, dd4hep::Position(dimensions.x_offset(), envYPos, 0.0)));
                envPhys.addPhysVolID("chamber", endcapIdCounter);
                dd4hep::DetElement envDE(rectangleEnvelopeDE, EndcapChamberName, endcapIdCounter);
                envDE.setPlacement(envPhys);

                // one DetElement per sensitive slice of this chamber placement
                for (int sensitiveSliceIndex = 0; sensitiveSliceIndex < (int)chamber.sensitiveSlices.size();
                     ++sensitiveSliceIndex) {
                  dd4hep::DetElement sliceDE(envDE, "slice_" + std::to_string(sensitiveSliceIndex),
                                             sensitiveSliceIndex);
                  sliceDE.setPlacement(chamber.sensitiveSlices[sensitiveSliceIndex]);
                }
              }
            } // chamberIndex
          } // rectangle
        } // side

        // ---- ENDCAP ABSORBER LAYER ----------------------------------------
      } else {
        int numEndcapAbsorberLayer = endcapAbsorberLayerCounter++;

        dd4hep::PolyhedraRegular endcapAbsorberEnvelope(numSides, endcapAbsorberLayerInnerRadius,
                                                        endcapAbsorberLayerOuterRadius, spec.thickness);
        std::string endcapAbsorberEnvelopeName =
            name + "-EndcapAbsorberLayer" + std::to_string(numEndcapAbsorberLayer + 1);
        dd4hep::Volume endcapAbsorberEnvVol(endcapAbsorberEnvelopeName, endcapAbsorberEnvelope, mat);

        dd4hep::PlacedVolume endcapAbsorberEnvelopePhys =
            endcapVolume.placeVolume(endcapAbsorberEnvVol, dd4hep::Position(0., 0., layerZCenter));
        dd4hep::DetElement endcapAbsorberEnvelopeDE(EndcapDE, endcapAbsorberEnvelopeName + "DE",
                                                    numEndcapAbsorberLayer + 1);
        endcapAbsorberEnvelopeDE.setPlacement(endcapAbsorberEnvelopePhys);
        endcapAbsorberEnvVol.setVisAttributes(lcdd, xmlDet.visStr());

        for (int side = 0; side < numSides; ++side) {
          // sideID = 100 * (endcap absorber layer number, from 1) + (side number, from 1)
          int sideID = (numEndcapAbsorberLayer + 1) * 100 + (side + 1);
          dd4hep::Trapezoid endcapAbsorber(spec.thickness / 2.0, spec.thickness / 2.0, endcapAbsorberSideLength / 2.0,
                                           endcapAbsorberSideLength2 / 2.0, endcapYLength / 2.0);
          std::string endcapAbsorberName = dd4hep::xml::_toString(sideID, "endcapAbsorber%d");
          dd4hep::Volume endcapAbsorberVol(endcapAbsorberName, endcapAbsorber, spec.matObj);

          double angle_degrees = shapeAngle * side;
          double angle_radians = angle_degrees * M_PI / 180.0;
          double ecRadMidRadius = endcapAbsorberLayerInnerRadius + endcapYLength / 2.0;
          double ecRXOffset = ecRadMidRadius * std::cos(angle_radians + halfShapeAngle_radians);
          double ecRYOffset = ecRadMidRadius * std::sin(angle_radians + halfShapeAngle_radians);

          dd4hep::RotationZ ecRRotZ(angle_radians + halfShapeAngle_radians);
          dd4hep::Rotation3D ecRRot(ecRRotZ);

          dd4hep::PlacedVolume endcapAbsorberPhys = endcapAbsorberEnvVol.placeVolume(
              endcapAbsorberVol, dd4hep::Transform3D(ecRRot * dd4hep::RotationY(90.0 * dd4hep::degree),
                                                     dd4hep::Position(ecRXOffset, ecRYOffset, 0.0)));
          dd4hep::DetElement endcapAbsorberDE(endcapAbsorberEnvelopeDE, endcapAbsorberName + "DE", sideID);
          endcapAbsorberDE.setPlacement(endcapAbsorberPhys);
          endcapAbsorberVol.setVisAttributes(lcdd.visAttributes("yoke_vis"));
        }
      }
    } // endcap sequence
  } // endcapType

  return detElement;
}

DECLARE_DETELEMENT(muonSystem_o1_v02, createmuonSystem_o1_v02)
