PETSC_DIR ?= /home/lwa/program/petsc-3.26.0
include $(PETSC_DIR)/lib/petsc/conf/variables

CXX := mpic++
TARGET := multiphysics
BUILD_DIR := build
SOURCES := $(wildcard src/main.cpp src/mesh/*.cpp src/fvm/*.cpp src/flow/*.cpp src/flow/multiphase/*.cpp src/material/*.cpp src/acoustic/*.cpp src/elastic/*.cpp src/neutron/*.cpp src/heat/*.cpp src/coupling/*.cpp)
OBJECTS := $(patsubst src/%.cpp,$(BUILD_DIR)/%.o,$(SOURCES))
DEPENDENCIES := $(OBJECTS:.o=.d)
PROJECT_FLAGS := -std=c++17 -O3 -Wall -Wextra -Wpedantic -Isrc -I$(PETSC_DIR)/include

PYTHON ?= python3

.PHONY: all clean meshes validate validate-turbulence validate-acoustic validate-elastic validate-multispecies validate-thermal validate-bump validate-neutron validate-reacting validate-multiphase validate-coupling validate-coupling-complex validate-nth cylinder-aeolian
all: $(TARGET)

meshes:
	$(PYTHON) cases/generate_meshes.py
	$(PYTHON) cases/generate_acoustic_meshes.py
	$(PYTHON) cases/generate_elastic_meshes.py
	$(PYTHON) cases/generate_multispecies_meshes.py
	$(PYTHON) cases/generate_thermal_meshes.py
	$(PYTHON) cases/generate_neutron_meshes.py
	$(PYTHON) cases/generate_reacting_meshes.py

validate: $(TARGET)
	./$(TARGET) cases/cavity
	./$(TARGET) cases/backstep
	./$(TARGET) cases/cylinder
	$(PYTHON) cases/validate.py
	$(PYTHON) cases/validate_turbulence.py --run
	$(PYTHON) cases/validate_acoustic.py --run
	$(PYTHON) cases/validate_elastic.py --run
	$(PYTHON) cases/validate_multispecies.py --run
	$(PYTHON) cases/validate_thermal_compressible.py --run
	$(PYTHON) cases/validate_neutron.py --run
	$(PYTHON) cases/validate_reacting.py --run

validate-turbulence: $(TARGET)
	$(PYTHON) cases/validate_turbulence.py --run

validate-acoustic: $(TARGET)
	$(PYTHON) cases/validate_acoustic.py --run

validate-elastic: $(TARGET)
	$(PYTHON) cases/validate_elastic.py --run

validate-multispecies: $(TARGET)
	$(PYTHON) cases/validate_multispecies.py --run

validate-thermal: $(TARGET)
	$(PYTHON) cases/validate_thermal_compressible.py --run
	$(PYTHON) cases/validate_bump.py --run

validate-bump: $(TARGET)
	$(PYTHON) cases/validate_bump.py --run

validate-neutron: $(TARGET)
	$(PYTHON) cases/validate_neutron.py --run

validate-reacting: $(TARGET)
	$(PYTHON) cases/validate_reacting.py --run

validate-multiphase: $(TARGET)
	$(PYTHON) cases/validate_multiphase.py --run

validate-coupling: $(TARGET)
	$(PYTHON) cases/validate_coupling.py --run

validate-coupling-complex: $(TARGET)
	$(PYTHON) cases/validate_coupling_complex.py --run

validate-nth: $(TARGET)
	$(PYTHON) cases/validate_nth.py --run

cylinder-aeolian: $(TARGET)
	$(PYTHON) cases/run_cylinder_aeolian.py --run

$(TARGET): $(OBJECTS)
	$(CXX) $(OBJECTS) -o $@ $(PETSC_KSP_LIB)

$(BUILD_DIR)/%.o: src/%.cpp
	@mkdir -p $(dir $@)
	$(CXX) $(PROJECT_FLAGS) -MMD -MP -c $< -o $@

clean:
	rm -rf $(BUILD_DIR) $(TARGET)

-include $(DEPENDENCIES)
