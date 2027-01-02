// Insulator nodes whose electric flux ends on the metal of an ohmic or Schottky contact (Open_TCAD addition, 2026-12-31).
// Their displacement current belongs to the contact, in the transient and in the small-signal solver.

#ifndef __insulator_displacement_h__
#define __insulator_displacement_h__

#include <vector>

class BoundaryCondition;
class BoundaryConditionCollector;
class FVM_Node;

struct ContactInsulator
{
  BoundaryCondition * bc;                  ///< the contact
  std::vector<const FVM_Node *> edge;      ///< insulator nodes of the contact itself: its edge also lies in the insulator
  std::vector<const FVM_Node *> faces;     ///< insulator nodes on the other faces of its metal
};

/// one entry per ohmic or Schottky contact with a terminal, with the nodes of this processor
void contact_insulators(BoundaryConditionCollector * bcs, std::vector<ContactInsulator> & contacts);

#endif
