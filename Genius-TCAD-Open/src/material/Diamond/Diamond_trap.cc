// Carrier traps of Diamond: the model is in include/material/trap_levels.h

#include "trap_levels.h"

extern "C"
{
  DLL_EXPORT_DECLARE  PMIS_Trap* PMIS_Diamond_Trap_Default (const PMIS_Environment& env)
  {
    return new TrapLevels(env, "Diamond");
  }
}
