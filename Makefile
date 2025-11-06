# Compiler and flags
CXX = g++
CXXFLAGS = -std=c++17 -Wall -Wextra -O2 -I.
LDFLAGS =

# Name of the executable
EXECUTABLE = main

# Source file
SOURCES = main.cpp

# Default target: build the executable
.PHONY: all
all: $(EXECUTABLE)

# Rule to build the executable
$(EXECUTABLE): $(SOURCES) include/DoubleDouble.h
	$(CXX) $(CXXFLAGS) $(SOURCES) -o $(EXECUTABLE) $(LDFLAGS)

# Target to run the test with --mode all
.PHONY: test
test: $(EXECUTABLE)
	./$(EXECUTABLE) --mode all --n 10000000 --m 1 --seed 4

# Target to clean up build artifacts
.PHONY: clean
clean:
	rm -f $(EXECUTABLE)

# A simple alias for 'test'
.PHONY: run
run: test