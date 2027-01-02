
#ifndef CELL_ENGINE_IM_GUI_MENU_H
#define CELL_ENGINE_IM_GUI_MENU_H

#include "DestinationPlatform.h"

#include <mpi.h>
#include <string>
#include <memory>

#include "Logger.h"
#include "StringUtils.h"
#include "Combinatorics.h"
#include "DateTimeUtils.h"
#include "ExceptionsMacro.h"

#include "CellEngineUseful.h"
#include "CellEngineConstants.h"
#include "CellEngineDataFile.h"
#include "CellEngineConfigData.h"
#include "CellEngineMPIProcess.h"

#ifdef USE_OPENGL
#include "imgui.h"
#include "imgui_impl_glfw.h"
#include "imgui_impl_opengl3.h"

#include "CellEngineGraphicsExecutionMeasureTimeStatisticsData.h"
#include "CellEngineOpenGLVisualiser.h"
#include "CellEngineOpenGLVisualiserOfVoxelSimulationSpace.h"
#include "CellEngineOpenGLVisualiserOfFullAtomSimulationSpace.h"
#endif

#include "CellEngineChemicalReactionsManager.h"
#include "CellEngineParticlesKindsManager.h"
#include "CellEngineWholeCellGenerationPhasesManager.h"
#include "CellEngineIllinoisDataCreator.h"
#include "CellEngineConfigurationFileReaderWriter.h"

#include "CellEngineWellStirredChemicalReactionsSimulation.h"

#include "CellEnginePDBDataFileReader.h"
#include "CellEngineDataBuilderForVoxelSimulationSpace.h"
#include "CellEngineDataBuilderForFullAtomSimulationSpace.h"

using namespace std;

class CellEngineImGuiMenu
{
public:
    #ifdef USE_OPENGL
    struct APPINFO
    {
        char Title[128];
        int WindowWidth;
        int WindowHeight;
        int MajorVersion;
        int MinorVersion;
        int Samples;
        union
        {
            struct
            {
                unsigned int FullScreen: 1;
                unsigned int VSync: 1;
                unsigned int Cursor: 1;
                unsigned int Stereo: 1;
                unsigned int Debug: 1;
                unsigned int Robust: 1;
            };
            unsigned int All;
        }
        Flags;
    };
    APPINFO Info{};
    #endif

public:
    static void InitializeLoggerManagerParameters()
    {
        try
        {
            const char *LogDirectory = "." OS_DIR_SEP;
            LoggersManagerObject.InitializeSpecialLogFiles(false, true, false, false, false, true, false, true, false);
            LoggersManagerObject.InitializeFilesNames({"AllMessages" });
            LoggersManagerObject.InitializeSelectiveWordsFunctions({[](const string &s){ return true; } });
            LoggersManagerObject.InitializeLoggerManagerDataForTask("CELL_RESULTS", LogDirectory, string("Logs." + GetActualDateTimeStandardCPP(".", ".", ".", ".", ".")), true, 0, function<void(const UnsignedInt &CurrentThreadId, const UnsignedInt FileNumber, const string &MessageStr)>());
            LoggersManagerObject.InitializePrintingParameters(CellEngineConfigDataObject.PrintLogToConsole, CellEngineConfigDataObject.PrintLogToFiles, CellEngineConfigDataObject.PrintLogLineNumberToConsole, CellEngineConfigDataObject.PrintLogDateTimeToConsole, CellEngineConfigDataObject.PrintLogProcessIdToConsole, CellEngineConfigDataObject.PrintLogProcessPriorityLevelToConsole, CellEngineConfigDataObject.PrintLogThreadIdToConsole, CellEngineConfigDataObject.PrintLogLineNumberToFile, CellEngineConfigDataObject.PrintLogDateTimeToFile, CellEngineConfigDataObject.PrintLogProcessIdToFile, CellEngineConfigDataObject.PrintLogProcessPriorityLevelToFile, CellEngineConfigDataObject.PrintLogThreadIdToFile, CellEngineConfigDataObject.MaximalNumberOfLinesInOneFile, CellEngineConfigDataObject.PrintLogToCommonFileWhenPrintLogToSpecialFile);
        }
        CATCH("initializing logger manager parameters")
    }

    static void StartLogger()
    {
        try
        {
            InitializeLoggerManagerParameters();

            LoggersManagerObject.Log(STREAM("CELL ENGINE START"));
        }
        CATCH("starting logger")
    }

    static void ReadInitConfiguration(const int argc, const char **argv)
    {
        try
        {
            UnsignedInt ExecuteCellStateId = 1;

            if (argc > 1)
                ExecuteCellStateId = stoi(argv[1]);
            else
                LoggersManagerObject.Log(STREAM("Lack of cell id to execute in program parameters"));

            CellEngineConfigurationFileReaderWriterObject.ReadCellConfigurationFile("CellEngineProjectConfig.xml", ExecuteCellStateId);
        }
        CATCH("reading init configuration")
    }

    #ifdef USE_OPENGL
    template<class T>
    static void ColorButton(const char *Text, float &VariableToChange, const float Step, const float MinValue, const float MaxValue, const float ColorParam, int &IDButton, T FunctionToExecute)
    {
        try
        {
            ImGui::PushID(IDButton);
            ImGui::PushStyleColor(ImGuiCol_Button, static_cast<ImVec4>(ImColor::HSV(ColorParam / 7.0f, 0.6f, 0.6f)));
            ImGui::PushStyleColor(ImGuiCol_ButtonHovered, static_cast<ImVec4>(ImColor::HSV(ColorParam / 7.0f, 0.7f, 0.7f)));
            ImGui::PushStyleColor(ImGuiCol_ButtonActive, static_cast<ImVec4>(ImColor::HSV(ColorParam / 7.0f, 0.8f, 0.8f)));
            if (ImGui::Button(Text))
                FunctionToExecute(VariableToChange, Step, MinValue, MaxValue);
            ImGui::PopStyleColor(3);
            ImGui::PopID();
            IDButton++;
        }
        CATCH("drawing color button");
    }

    static void DrawPlusMinusScalarButton(float &VariableToChange, const float Step, const float MinValue, const float MaxValue, const string &Description, int &IDButton)
    {
        try
        {
            ColorButton(" - ", VariableToChange, Step, MinValue, MaxValue, 0, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue){ if (VariableToChange - Step >= MinValue) VariableToChange -= Step; });
            ImGui::SameLine();
            ColorButton(" + ", VariableToChange, Step, MinValue, MaxValue, 3, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue){ if (VariableToChange + Step <= MaxValue) VariableToChange += Step; });
            ImGui::SameLine();
            ImGui::Text("%s", string(to_string(VariableToChange) + " [" + Description + "]").c_str());
        }
        CATCH("drawing plus minus scalar button");
    }

public:
    static void MenuParametersMenu(bool &ModifiableWindow)
    {
        try
        {
            if (ImGui::CollapsingHeader("Menu Parameters"))
            {
                ImGui::Checkbox("Menu Type Of Colors - Light Style", &CellEngineConfigDataObject.ImGuiLightVersion);
                ImGui::Checkbox("Modifiable Window", &ModifiableWindow);
            }
        }
        CATCH("executing menu parameters menu");
    }

    static void ViewMoveMenu(int &IDButton)
    {
        try
        {
            if (ImGui::CollapsingHeader("View Move", ImGuiTreeNodeFlags_DefaultOpen))
            {
                DrawPlusMinusScalarButton(CellEngineConfigDataObject.ViewXMoveShortStep, 1, 1, 10, "View X Move Short Step", IDButton);
                DrawPlusMinusScalarButton(CellEngineConfigDataObject.ViewYMoveShortStep, 1, 1, 10, "View Y Move Short Step", IDButton);
                DrawPlusMinusScalarButton(CellEngineConfigDataObject.ViewZMoveShortStep, 1, 1, 10, "View Z Move Short Step", IDButton);

                DrawPlusMinusScalarButton(CellEngineConfigDataObject.ViewPositionX, CellEngineConfigDataObject.ViewXMoveShortStep, -3000, 3000, "View X Change Using Short Step", IDButton);
                DrawPlusMinusScalarButton(CellEngineConfigDataObject.ViewPositionY, CellEngineConfigDataObject.ViewYMoveShortStep, -3000, 3000, "View Y Change Using Short Step", IDButton);
                DrawPlusMinusScalarButton(CellEngineConfigDataObject.ViewPositionZ, CellEngineConfigDataObject.ViewZMoveShortStep, -3000, 3000, "View Z Change Using Short Step", IDButton);

                DrawPlusMinusScalarButton(CellEngineConfigDataObject.ViewXMoveLongStep, 10, 0, 100, "View X Move Long Step", IDButton);
                DrawPlusMinusScalarButton(CellEngineConfigDataObject.ViewYMoveLongStep, 10, 0, 100, "View Y Move Long Step", IDButton);
                DrawPlusMinusScalarButton(CellEngineConfigDataObject.ViewZMoveLongStep, 10, 0, 100, "View Z Move Long Step", IDButton);

                DrawPlusMinusScalarButton(CellEngineConfigDataObject.ViewPositionX, CellEngineConfigDataObject.ViewXMoveLongStep, -3000, 3000, "View X Change Using Long Step", IDButton);
                DrawPlusMinusScalarButton(CellEngineConfigDataObject.ViewPositionY, CellEngineConfigDataObject.ViewYMoveLongStep, -3000, 3000, "View Y Change Using Long Step", IDButton);
                DrawPlusMinusScalarButton(CellEngineConfigDataObject.ViewPositionZ, CellEngineConfigDataObject.ViewZMoveLongStep, -3000, 3000, "View Z Change Using Long Step", IDButton);

                ImGui::Checkbox("View Change Using Long Step", &CellEngineConfigDataObject.ViewChangeUsingLongStep);
            }
        }
        CATCH("executing view move menu");
    }

    static void CameraMoveMenu(int &IDButton)
    {
        try
        {
            if (ImGui::CollapsingHeader("Camera Move"))
            {
                DrawPlusMinusScalarButton(CellEngineConfigDataObject.CameraXMoveShortStep, 1, 1, 10, "Camera X Move Short Step", IDButton);
                DrawPlusMinusScalarButton(CellEngineConfigDataObject.CameraYMoveShortStep, 1, 1, 10, "Camera Y Move Short Step", IDButton);
                DrawPlusMinusScalarButton(CellEngineConfigDataObject.CameraZMoveShortStep, 1, 1, 10, "Camera Z Move Short Step", IDButton);

                DrawPlusMinusScalarButton(CellEngineConfigDataObject.CameraXPosition, CellEngineConfigDataObject.CameraXMoveShortStep, -3000, 3000, "Camera X Position Change Using Short Step", IDButton);
                DrawPlusMinusScalarButton(CellEngineConfigDataObject.CameraYPosition, CellEngineConfigDataObject.CameraYMoveShortStep, -3000, 3000, "Camera Y Position Change Using Short Step", IDButton);
                DrawPlusMinusScalarButton(CellEngineConfigDataObject.CameraZPosition, CellEngineConfigDataObject.CameraZMoveShortStep, -3000, 3000, "Camera Z Position Change Using Short Step", IDButton);

                DrawPlusMinusScalarButton(CellEngineConfigDataObject.CameraXMoveLongStep, 10, 0, 100, "Camera X Move Long Step", IDButton);
                DrawPlusMinusScalarButton(CellEngineConfigDataObject.CameraYMoveLongStep, 10, 0, 100, "Camera Y Move Long Step", IDButton);
                DrawPlusMinusScalarButton(CellEngineConfigDataObject.CameraZMoveLongStep, 10, 0, 100, "Camera Z Move Long Step", IDButton);

                DrawPlusMinusScalarButton(CellEngineConfigDataObject.CameraXPosition, CellEngineConfigDataObject.CameraXMoveLongStep, -3000, 3000, "Camera X Position Change Using Long Step", IDButton);
                DrawPlusMinusScalarButton(CellEngineConfigDataObject.CameraYPosition, CellEngineConfigDataObject.CameraYMoveLongStep, -3000, 3000, "Camera Y Position Change Using Long Step", IDButton);
                DrawPlusMinusScalarButton(CellEngineConfigDataObject.CameraZPosition, CellEngineConfigDataObject.CameraZMoveLongStep, -3000, 3000, "Camera Z Position Change Using Long Step", IDButton);
            }
        }
        CATCH("executing camera move menu");
    }

    static void RotationAngleMenu(int &IDButton)
    {
        try
        {
            if (ImGui::CollapsingHeader("Rotation Angle"))
            {
                DrawPlusMinusScalarButton(CellEngineConfigDataObject.RotationAngle1, 1, -360, 360, "Rotation Angle 1", IDButton);
                DrawPlusMinusScalarButton(CellEngineConfigDataObject.RotationAngle2, 1, -360, 360, "Rotation Angle 2", IDButton);
                DrawPlusMinusScalarButton(CellEngineConfigDataObject.RotationAngle3, 1, -360, 360, "Rotation Angle 3", IDButton);
            }
        }
        CATCH("executing rotation angle menu");
    }

    static void SizeOfAtomsMenu(int &IDButton)
    {
        try
        {
            if (ImGui::CollapsingHeader("Size Of Atoms"))
            {
                DrawPlusMinusScalarButton(CellEngineConfigDataObject.SizeOfAtomChangeStep, 0.01, 0, 10, "Size Of Atoms Change Step", IDButton);
                DrawPlusMinusScalarButton(CellEngineConfigDataObject.MainSizeOfAtom, CellEngineConfigDataObject.SizeOfAtomChangeStep, 0, 10, "Size Of Atoms 3 Axis", IDButton);
                CellEngineConfigDataObject.SizeOfAtomX = CellEngineConfigDataObject.MainSizeOfAtom;
                CellEngineConfigDataObject.SizeOfAtomY = CellEngineConfigDataObject.MainSizeOfAtom;
                CellEngineConfigDataObject.SizeOfAtomZ = CellEngineConfigDataObject.MainSizeOfAtom;
            }
        }
        CATCH("executing size of atoms menu");
    }

    static void FilmMenu(int &IDButton)
    {
        try
        {
            if (ImGui::CollapsingHeader("Film"))
            {
                float Nothing;
                ColorButton(" START ", Nothing, 0, 0, 0, 3, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue){ CellEngineDataFileObjectPointer->StartFilmOfStructures(); });

                ImGui::SameLine();
                if (ImGui::Button(" NEXT "))
                    CellEngineDataFileObjectPointer->ShowNextStructure();

                ImGui::SameLine();
                if (ImGui::Button(" PREV "))
                    CellEngineDataFileObjectPointer->ShowPrevStructure();

                ImGui::SameLine();

                ColorButton(" STOP ", Nothing, 0, 0, 0, 0, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue){ CellEngineDataFileObjectPointer->StopFilmOfStructures(); });
            }
        }
        CATCH("executing film menu");
    }

    static void ShapeOfAtomsMenu()
    {
        try
        {
            if (ImGui::CollapsingHeader("Shape of particles - atoms"))
            {
                ImGui::RadioButton("Sphere", &CellEngineConfigDataObject.ChosenShapeOfAtoms, 1);
                ImGui::SameLine();
                ImGui::RadioButton("Cube", &CellEngineConfigDataObject.ChosenShapeOfAtoms, 2);
                ImGui::SameLine();
                ImGui::RadioButton("Torus", &CellEngineConfigDataObject.ChosenShapeOfAtoms, 3);
            }
        }
        CATCH("executing shape of atoms men");
    }

    static void PickedAtomDetailedInformationMenu()
    {
        try
        {
            if (ImGui::CollapsingHeader("Picked Atom Detailed Information", ImGuiTreeNodeFlags_DefaultOpen))
            {
                ImGui::Checkbox("Show details of picked atom", &CellEngineConfigDataObject.ShowDetailsOfPickedAtomParticle);

                ImGui::Checkbox("Print atom description on screen", &CellEngineConfigDataObject.PrintAtomDescriptionOnScreen);

                ImGui::Checkbox("Render the whole picked particle in one picking color for voxel space", &CellEngineConfigDataObject.RenderTheWholePickedParticleInOnePickingColorForVoxelSpace);

                if (CellEngineConfigDataObject.ShowDetailsOfPickedAtomParticle == true)
                {
                    ImGui::Text("ATOM DATA:");
                    ImGui::Text("%s", string(CellEngineUseful::AtomDescriptionTextsObject.Texts[0] + " " + CellEngineUseful::AtomDescriptionTextsObject.Texts[1]).c_str());
                    ImGui::Text("%s", string(CellEngineUseful::AtomDescriptionTextsObject.Texts[2] + " " + CellEngineUseful::AtomDescriptionTextsObject.Texts[3]).c_str());
                    ImGui::Text("%s", string(CellEngineUseful::AtomDescriptionTextsObject.Texts[4] + " " + CellEngineUseful::AtomDescriptionTextsObject.Texts[5]).c_str());
                    ImGui::Text("%s", string(CellEngineUseful::AtomDescriptionTextsObject.Texts[6]).c_str());
                }
            }
        }
        CATCH("executing picket atom detailed information");
    }

    static string AlignString(const string& InputStr, const UnsignedInt Size, const UnsignedInt PrefixSize = 3)
    {
        // [V32 2027-01] CORRECTED, and this is a change in YOUR function, which I would not make without saying so plainly.
        //
        // WHAT WAS WRONG. Size and the length of the text are both whole numbers WITHOUT A SIGN. When the text handed in is LONGER than Size, the
        // subtraction Size - InputStr.length() does not become a negative number - it wraps round to an enormous one, close to eighteen million
        // million million - and asking for a text of that many spaces is impossible, so it throws "basic_string::_M_create". Because a whole menu
        // function sits inside one single catch, ONE over-long text stops that entire menu from being drawn and the error names only the function.
        //
        // This could not be put right by shortening the texts one at a time, because the texts which were over-long are built WHILE THE PROGRAM IS
        // RUNNING, out of the name of a phase, the name of a file, or a count of particles, so their length is not known when the program is written.
        //
        // NOW: a text which is longer than the width is simply NOT padded, instead of stopping the menu. Nothing else about this function changes:
        // for every text which fits, the result is exactly what it was before, to the character.
        return string(PrefixSize, ' ') + InputStr + string(Size > InputStr.length() ? Size - InputStr.length() : 0, ' ');
    }

    static void RenderingInformationMenu()
    {
        try
        {
            if (ImGui::CollapsingHeader("Rendering Information", ImGuiTreeNodeFlags_DefaultOpen))
            {
                constexpr UnsignedInt StringLength = 54;

                ImGui::Checkbox("Render Cell with Parallel CPU Computing", &CellEngineConfigDataObject.RenderCellWithParallelCPUComputing);

                ImGui::Text("%s", CellEngineConfigDataObject.TimeParametersOfRenderingStr.c_str());

                ImGui::Text("%s", GetDurationTimeInOneLineSecondsOnly(CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForPreparingParticlesForDrawingByCPUComputationsPhase1, AlignString("PreparingParticlesForDrawingByCPUComputationsPhase1 = ", StringLength, 0).c_str(), "E").c_str());
                CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForPreparingParticlesForDrawingByCPUComputationsPhase1 = std::chrono::seconds::zero();
                ImGui::Text("%s", GetDurationTimeInOneLineSecondsOnly(CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForPreparingParticlesForDrawingByCPUComputationsPhase2, AlignString("PreparingParticlesForDrawingByCPUComputationsPhase2 = ", StringLength, 0).c_str(), "E").c_str());
                CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForPreparingParticlesForDrawingByCPUComputationsPhase2 = std::chrono::seconds::zero();

                ImGui::Text("%s", GetDurationTimeInOneLineSecondsOnly(CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForComputingViewAndModelMatrixesByCPUForDrawingParticles, AlignString("ViewModelMatrixesTime = ", StringLength, 0).c_str(), "E").c_str());
                CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForComputingViewAndModelMatrixesByCPUForDrawingParticles = std::chrono::seconds::zero();
                ImGui::Text("%s", GetDurationTimeInOneLineSecondsOnly(CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForComputingViewAndModelMatrixesAndVisibilityByCPUForDrawingParticles, AlignString("ViewModelMatrixesVisibilityTime = ", StringLength, 0).c_str(), "E").c_str());
                CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForComputingViewAndModelMatrixesAndVisibilityByCPUForDrawingParticles = std::chrono::seconds::zero();

                ImGui::Text("%s", GetDurationTimeInOneLineSecondsOnly(CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForCopyingParticlesAndAtomsToGPUMemoryForComputations, AlignString("CopyingParticlesAndAtomsToGPUMemoryTime = ", StringLength, 0).c_str(), "E").c_str());
                CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForCopyingParticlesAndAtomsToGPUMemoryForComputations = std::chrono::seconds::zero();
                ImGui::Text("%s", GetDurationTimeInOneLineSecondsOnly(CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForComputationsOfParticlesInGPUInComputeShader, AlignString("ComputationsOfParticlesInGPUInComputeShaderTime = ", StringLength, 0).c_str(), "E").c_str());
                CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForComputationsOfParticlesInGPUInComputeShader = std::chrono::seconds::zero();

                ImGui::Text("%s", GetDurationTimeInOneLineSecondsOnly(CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForSwapingGraphicBuffersForDrawingParticles, AlignString("SwapingGraphicBuffersTime = ", StringLength, 0).c_str(), "E").c_str());
                CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForSwapingGraphicBuffersForDrawingParticles = std::chrono::seconds::zero();
                ImGui::Text("%s", GetDurationTimeInOneLineSecondsOnly(CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForDrawingParticlesWithSwapingGraphicBuffers, AlignString("DrawingParticlesWithSwapingGraphicBuffersTime = ", StringLength, 0).c_str(), "E").c_str());
                CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForDrawingParticlesWithSwapingGraphicBuffers = std::chrono::seconds::zero();

                ImGui::Text("%s", GetDurationTimeInOneLineSecondsOnly(CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForDrawingParticles, AlignString("DrawingParticlesTime = ", StringLength, 0).c_str(), "E").c_str());
                CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForDrawingParticles = std::chrono::seconds::zero();
                ImGui::Text("%s", GetDurationTimeInOneLineSecondsOnly(CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForDrawingImGuiMenu, AlignString("DrawingImGuiMenuTime = ", StringLength, 0).c_str(), "E").c_str());
                CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForDrawingImGuiMenu = std::chrono::seconds::zero();

                ImGui::Text("%s", CellEngineConfigDataObject.NumberOfRenderedAtomsParametersOfRenderingStr.c_str());

                ImGui::Checkbox("Log parameters of rendering to file", &CellEngineConfigDataObject.LogParametersOfRenderingToFile);
            }
        }
        CATCH("executing rendering information menu");
    }

    static void BackgroundMenu()
    {
        try
        {
            if (ImGui::CollapsingHeader("Background"))
            {
                for (UnsignedInt BackgroundColorIndex = 1; BackgroundColorIndex <= 3; BackgroundColorIndex++)
                {
                    auto BackgroundColor = ImVec4(CellEngineConfigDataObject.BackgroundColors[BackgroundColorIndex].X(), CellEngineConfigDataObject.BackgroundColors[BackgroundColorIndex].Y(), CellEngineConfigDataObject.BackgroundColors[BackgroundColorIndex].Z(), 1.00f);
                    ImGui::ColorEdit3(string("Background Color " + to_string(BackgroundColorIndex)).c_str(), reinterpret_cast<float*>(&BackgroundColor));
                    CellEngineConfigDataObject.BackgroundColors[BackgroundColorIndex] = vmath::vec3(BackgroundColor.x, BackgroundColor.y, BackgroundColor.z);
                }
                const char *BackgroundColorComboBoxItems[] = { "Background Color 1", "Background Color 2", "Background Color 3" };
                static int BackgroundColorComboBoxItemsIndex = static_cast<int>(CellEngineConfigDataObject.ChosenBackgroundColor - 1);
                ImGui::Combo(" Chosen Background Color", &BackgroundColorComboBoxItemsIndex, BackgroundColorComboBoxItems, IM_ARRAYSIZE(BackgroundColorComboBoxItems));
                CellEngineConfigDataObject.ChosenBackgroundColor = BackgroundColorComboBoxItemsIndex + 1;
            }
        }
        CATCH("executing background menu");
    }

    static void MenuWindow1(const ImGuiWindowFlags WindowFlags, bool& ModifiableWindow)
    {
        try
        {
            if (ModifiableWindow == false)
                ImGui::Begin("Cell Engine Visualiser", nullptr, WindowFlags);
            else
                ImGui::Begin("Cell Engine Visualiser");

            ImGui::Text("STATUS");

            MenuParametersMenu(ModifiableWindow);

            int IDButton = 1;

            ViewMoveMenu(IDButton);

            CameraMoveMenu(IDButton);

            RotationAngleMenu(IDButton);

            SizeOfAtomsMenu(IDButton);

            FilmMenu(IDButton);

            ShapeOfAtomsMenu();

            PickedAtomDetailedInformationMenu();

            RenderingInformationMenu();

            BackgroundMenu();

            ImGui::End();
        }
        CATCH("executing menu window 1");
    }

public:
    static void DensityOfDrawnAtomsMenu()
    {
        try
        {
            const char *DensityOfDrawnAtomsComboBoxItems[] = { "1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "100", "AUTOMATIC" };
            int DensityOfDrawnAtomsItemIndex;
            switch (CellEngineConfigDataObject.LoadOfAtomsStep)
            {
                case 1 : DensityOfDrawnAtomsItemIndex = 0; break;
                case 2 : DensityOfDrawnAtomsItemIndex = 1; break;
                case 3 : DensityOfDrawnAtomsItemIndex = 2; break;
                case 4 : DensityOfDrawnAtomsItemIndex = 3; break;
                case 5 : DensityOfDrawnAtomsItemIndex = 4; break;
                case 6 : DensityOfDrawnAtomsItemIndex = 5; break;
                case 7 : DensityOfDrawnAtomsItemIndex = 6; break;
                case 8 : DensityOfDrawnAtomsItemIndex = 7; break;
                case 9 : DensityOfDrawnAtomsItemIndex = 8; break;
                case 10 : DensityOfDrawnAtomsItemIndex = 9; break;
                case 100 : DensityOfDrawnAtomsItemIndex = 10; break;
                default : break;
            }
            if (CellEngineConfigDataObject.AutomaticChangeOfLoadAtomsStep == true)
                DensityOfDrawnAtomsItemIndex = 11;
            ImGui::Combo(" Density Of Drawn Atoms", &DensityOfDrawnAtomsItemIndex, DensityOfDrawnAtomsComboBoxItems, IM_ARRAYSIZE(DensityOfDrawnAtomsComboBoxItems));
            switch (DensityOfDrawnAtomsItemIndex)
            {
                case 0 : CellEngineConfigDataObject.LoadOfAtomsStep = 1; CellEngineConfigDataObject.AutomaticChangeOfLoadAtomsStep = false; break;
                case 1 : CellEngineConfigDataObject.LoadOfAtomsStep = 2; CellEngineConfigDataObject.AutomaticChangeOfLoadAtomsStep = false; break;
                case 2 : CellEngineConfigDataObject.LoadOfAtomsStep = 3; CellEngineConfigDataObject.AutomaticChangeOfLoadAtomsStep = false; break;
                case 3 : CellEngineConfigDataObject.LoadOfAtomsStep = 4; CellEngineConfigDataObject.AutomaticChangeOfLoadAtomsStep = false; break;
                case 4 : CellEngineConfigDataObject.LoadOfAtomsStep = 5; CellEngineConfigDataObject.AutomaticChangeOfLoadAtomsStep = false; break;
                case 5 : CellEngineConfigDataObject.LoadOfAtomsStep = 6; CellEngineConfigDataObject.AutomaticChangeOfLoadAtomsStep = false; break;
                case 6 : CellEngineConfigDataObject.LoadOfAtomsStep = 7; CellEngineConfigDataObject.AutomaticChangeOfLoadAtomsStep = false; break;
                case 7 : CellEngineConfigDataObject.LoadOfAtomsStep = 8; CellEngineConfigDataObject.AutomaticChangeOfLoadAtomsStep = false; break;
                case 8 : CellEngineConfigDataObject.LoadOfAtomsStep = 9; CellEngineConfigDataObject.AutomaticChangeOfLoadAtomsStep = false; break;
                case 9 : CellEngineConfigDataObject.LoadOfAtomsStep = 10; CellEngineConfigDataObject.AutomaticChangeOfLoadAtomsStep = false; break;
                case 10 : CellEngineConfigDataObject.LoadOfAtomsStep = 100; CellEngineConfigDataObject.AutomaticChangeOfLoadAtomsStep = false; break;
                case 11 : CellEngineConfigDataObject.AutomaticChangeOfLoadAtomsStep = true; break;
                default : break;
            }

            CellEngineConfigDataObject.LoadOfAtomsStepX = CellEngineConfigDataObject.LoadOfAtomsStepY = CellEngineConfigDataObject.LoadOfAtomsStepZ = CellEngineConfigDataObject.LoadOfAtomsStep;

            // [V40 2027-01] A DENSITY OF ITS OWN FOR THE NUCLEOTIDES OF DNA AND RNA.
            // The density above thins out the WALK OF THE GRID. The nucleotides are taken straight from the list of particles and the walk never
            // touches them, so without this every one of the more than two million voxels of the chromosome went to the card on every frame.
            // On AUTOMATIC it is put to 9 by itself as soon as the whole cell is seen from outside, and back to 1 when the view is near.
            // [V40corrected 2027-01] AUTOMATIC is the last entry, exactly as in the density above. While AUTOMATIC is chosen the program puts
            // 9 when the whole cell is seen from outside and 1 when the view is near. Choosing a NUMBER turns the automatic choosing off, so the
            // number stays until it is changed again - in v40 it was written over on the very next frame, which is why it came back to 9.
            const char *DensityOfDrawnNucleotidesComboBoxItems[] = { "1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "20", "50", "100", "AUTOMATIC" };
            const UnsignedInt StepsOfDensityOfDrawnNucleotides[] = { 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 20, 50, 100 };

            int DensityOfDrawnNucleotidesItemIndex = IM_ARRAYSIZE(StepsOfDensityOfDrawnNucleotides);
            if (CellEngineConfigDataObject.AutomaticChangeOfLoadOfNucleotidesStep == false)
                for (int IndexOfStep = 0; IndexOfStep < IM_ARRAYSIZE(StepsOfDensityOfDrawnNucleotides); IndexOfStep++)
                    if (StepsOfDensityOfDrawnNucleotides[IndexOfStep] == CellEngineConfigDataObject.LoadOfNucleotidesOfDNAAndRNAStep)
                        DensityOfDrawnNucleotidesItemIndex = IndexOfStep;

            ImGui::Combo(" Density Of Drawn Nucleotides Of DNA And RNA", &DensityOfDrawnNucleotidesItemIndex, DensityOfDrawnNucleotidesComboBoxItems, IM_ARRAYSIZE(DensityOfDrawnNucleotidesComboBoxItems));

            if (DensityOfDrawnNucleotidesItemIndex == IM_ARRAYSIZE(StepsOfDensityOfDrawnNucleotides))
                CellEngineConfigDataObject.AutomaticChangeOfLoadOfNucleotidesStep = true;
            else
            {
                CellEngineConfigDataObject.AutomaticChangeOfLoadOfNucleotidesStep = false;
                CellEngineConfigDataObject.LoadOfNucleotidesOfDNAAndRNAStep = StepsOfDensityOfDrawnNucleotides[DensityOfDrawnNucleotidesItemIndex];
            }

            ImGui::Checkbox("Render Z Ax With Density 1", &CellEngineConfigDataObject.RenderZAxWithDensity1);
            if (CellEngineConfigDataObject.RenderZAxWithDensity1 == true)
                CellEngineConfigDataObject.LoadOfAtomsStepZ = CellEngineConfigDataObject.LoadOfAtomsStep - 1;
        }
        CATCH("executing of density of drawn atoms menu");
    }

    static void DetailedVisibilityParametersOfParticles()
    {
        try
        {
            ImGui::Checkbox("Show Atoms In Each Part Of the Cell", &CellEngineConfigDataObject.ShowAtomsInEachPartOfTheCellWhenObserverIsFromOutside);
            ImGui::Checkbox("Draw DNA And RNA Of One Voxel Straight From The List Of Particles", &CellEngineConfigDataObject.DrawParticlesOfDNAAndRNAOfOneVoxelStraightFromTheListOfParticles);
            ImGui::Checkbox("Judge The Whole Block Of Voxels And Not Only Its Corner (slower)", &CellEngineConfigDataObject.JudgeTheWholeBlockOfVoxelsAndNotOnlyItsCorner);
            ImGui::Checkbox("Check The Tables Of Particles And Atoms Sent To The Card (for looking into a fault)", &CellEngineConfigDataObject.CheckTheTablesOfParticlesAndAtomsSentToTheCard);
            ImGui::Checkbox("Draw Bonds Between Atoms", &CellEngineConfigDataObject.DrawBondsBetweenAtoms);
            ImGui::Checkbox("Render Objects", &CellEngineOpenGLVisualiserPointer->RenderObjectsBool);
        }
        CATCH("drawing visibility parameters of particles")
    }

    static bool ComparisonOfParticle(const ParticleKind& P1, const ParticleKind& P2)
    {
        if (P1.ParticleKindSpecialDataSector.empty() == false && P2.ParticleKindSpecialDataSector.empty() == false)
        {
            if (ParticlesKindsManager::ConvertParticleTypeToString(P1.ParticleKindSpecialDataSector.back().ParticleType) < ParticlesKindsManager::ConvertParticleTypeToString(P2.ParticleKindSpecialDataSector.back().ParticleType))
                return true;
            if (ParticlesKindsManager::ConvertParticleTypeToString(P1.ParticleKindSpecialDataSector.back().ParticleType) == ParticlesKindsManager::ConvertParticleTypeToString(P2.ParticleKindSpecialDataSector.back().ParticleType))
                return P1.IdStr < P2.IdStr;
        }
        return false;
    }

    static void TypesOfVisibilityMenu()
    {
        try
        {
            // [V39 2027-01] the three new choices show everything EXCEPT the nucleic acid named, which is the opposite of "ONLY DNA" and
            // "ONLY RNA". The four choices which were here before are kept exactly as they were, and keep their places in the list.
            const char *TypesOfVisibilityComboBoxItems[] = { "ALL", "ONLY DNA", "ONLY RNA", "SELECTED", "ALL WITHOUT DNA", "ALL WITHOUT RNA", "ALL WITHOUT DNA AND RNA" };

            static int TypesOfVisibilityComboBoxCurrentItemIndex = 0;
            static int PrevTypesOfVisibilityComboBoxCurrentItemIndex = 0;

            ImGui::Combo(" Types of Visibility", &TypesOfVisibilityComboBoxCurrentItemIndex, TypesOfVisibilityComboBoxItems, IM_ARRAYSIZE(TypesOfVisibilityComboBoxItems));

            if (PrevTypesOfVisibilityComboBoxCurrentItemIndex != TypesOfVisibilityComboBoxCurrentItemIndex)
                switch (TypesOfVisibilityComboBoxCurrentItemIndex)
                {
                    case 0 : CellEngineOpenGLVisualiserPointer->SetVisibilityOfAllParticles(true); break;
                    case 1 : CellEngineOpenGLVisualiserPointer->SetVisibilityOfParticlesExcept(CellEngineConfigDataObject.DNAIdentifier, false); break;
                    case 2 : CellEngineOpenGLVisualiserPointer->SetVisibilityOfParticlesExcept(CellEngineConfigDataObject.RNAIdentifier, false); break;
                    case 4 : CellEngineOpenGLVisualiserPointer->SetVisibilityOfAllParticlesExceptNucleicAcids(true, false); break;
                    case 5 : CellEngineOpenGLVisualiserPointer->SetVisibilityOfAllParticlesExceptNucleicAcids(false, true); break;
                    case 6 : CellEngineOpenGLVisualiserPointer->SetVisibilityOfAllParticlesExceptNucleicAcids(true, true); break;
                    default : break;
                }

            if (TypesOfVisibilityComboBoxCurrentItemIndex == 3)
                if (ImGui::CollapsingHeader("Particles Kinds", ImGuiTreeNodeFlags_DefaultOpen))
                {
                    vector<ParticleKind> LocalParticlesKindsForImGuiSelection;

                    for (const auto& ParticlesKindsMapElement : ParticlesKindsManagerObject.ParticlesKinds | views::values)
                        if (ParticlesKindsMapElement.IdStr.starts_with(JCVISYN3APredStr) || ParticlesKindsMapElement.IdStr.starts_with("particle_") || ParticlesKindsMapElement.IdStr.starts_with("trna_") || ParticlesKindsMapElement.IdStr.starts_with("mrna_") || ParticlesKindsMapElement.IdStr.starts_with("rrna_") || ParticlesKindsMapElement.IdStr.starts_with("M_"))
                            LocalParticlesKindsForImGuiSelection.emplace_back(ParticlesKindsMapElement);

                    ranges::sort(LocalParticlesKindsForImGuiSelection, ComparisonOfParticle);

                    for (auto &ParticlesKindForImGuiSelectionObject : LocalParticlesKindsForImGuiSelection)
                    {
                        string TypeStr = "Unknown Type ";
                        if (ParticlesKindForImGuiSelectionObject.ParticleKindSpecialDataSector.empty() == false)
                            TypeStr = ParticlesKindsManager::ConvertParticleTypeToString(ParticlesKindForImGuiSelectionObject.ParticleKindSpecialDataSector.back().ParticleType);
                        ImGui::Checkbox(string(to_string(ParticlesKindForImGuiSelectionObject.ParticleKindId) + " " + "T = " + TypeStr + " " + ParticlesKindForImGuiSelectionObject.IdStr + " " + (ParticlesKindForImGuiSelectionObject.Name.starts_with("M_") ? ParticlesKindForImGuiSelectionObject.Name : "") + (ParticlesKindForImGuiSelectionObject.Formula != ParticlesKindForImGuiSelectionObject.IdStr && ParticlesKindForImGuiSelectionObject.Formula.empty() == false ? ("F = " + ParticlesKindForImGuiSelectionObject.Formula + " ") : "")).c_str(), &ParticlesKindForImGuiSelectionObject.GraphicData.Visible);
                    }

                    for (const auto &ParticleKindForImGuiSelectionObject: LocalParticlesKindsForImGuiSelection)
                        ParticlesKindsManagerObject.GetParticleKind(ParticleKindForImGuiSelectionObject.ParticleKindId).GraphicData.Visible = ParticleKindForImGuiSelectionObject.GraphicData.Visible;
                }

            PrevTypesOfVisibilityComboBoxCurrentItemIndex = TypesOfVisibilityComboBoxCurrentItemIndex;
        }
        CATCH("executing types of visibility menu");
    }

    static void ChangeNumberOfParticlesMenu()
    {
        try
        {
            if (ImGui::CollapsingHeader("Particles Kinds Add / Remove", ImGuiTreeNodeFlags_None))
            {
                if (CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer != nullptr)
                {
                    vector<ParticleKind> LocalParticlesKindsForImGuiSelection;
                    for (const auto& ParticlesKindsMapElement : ParticlesKindsManagerObject.ParticlesKinds | views::values)
                        if (ParticlesKindsMapElement.IdStr.starts_with(JCVISYN3APredStr) || ParticlesKindsMapElement.IdStr.starts_with("particle_") || ParticlesKindsMapElement.IdStr.starts_with("trna_") || ParticlesKindsMapElement.IdStr.starts_with("mrna_") || ParticlesKindsMapElement.IdStr.starts_with("rrna_") || ParticlesKindsMapElement.IdStr.starts_with("M_"))
                            LocalParticlesKindsForImGuiSelection.emplace_back(ParticlesKindsMapElement);

                    ranges::sort(LocalParticlesKindsForImGuiSelection, ComparisonOfParticle);

                    vector<bool> LocalParticleKindSelection;
                    for (auto &ParticlesKindForImGuiSelectionObject : LocalParticlesKindsForImGuiSelection)
                        if (ParticlesKindForImGuiSelectionObject.ParticleKindSpecialDataSector.empty() == false)
                            ImGui::Checkbox(string(to_string(ParticlesKindForImGuiSelectionObject.ParticleKindId) + " " + "T = " + ParticlesKindsManager::ConvertParticleTypeToString(ParticlesKindForImGuiSelectionObject.ParticleKindSpecialDataSector.back().ParticleType) + " " + ParticlesKindForImGuiSelectionObject.IdStr + " " + (ParticlesKindForImGuiSelectionObject.Name.starts_with("M_") ? ParticlesKindForImGuiSelectionObject.Name : "") + (ParticlesKindForImGuiSelectionObject.Formula != ParticlesKindForImGuiSelectionObject.IdStr && ParticlesKindForImGuiSelectionObject.Formula.empty() == false ? ("F = " + ParticlesKindForImGuiSelectionObject.Formula + " ") : "")).c_str(), &ParticlesKindForImGuiSelectionObject.GraphicData.Selected);

                    for (const auto &ParticleKindForImGuiSelectionObject : LocalParticlesKindsForImGuiSelection)
                        ParticlesKindsManagerObject.GetParticleKind(ParticleKindForImGuiSelectionObject.ParticleKindId).GraphicData.Selected = ParticleKindForImGuiSelectionObject.GraphicData.Selected;

                    static int NumberOfParticlesToSub[1] = { 100 };
                    ImGui::DragInt("SUB", NumberOfParticlesToSub, 1, 0, 1000, "%d", ImGuiSliderFlags_AlwaysClamp);
                    if (ImGui::Button("SUB PARTICLES") == true)
                        for (const auto &ParticleKindForImGuiSelectionObject: LocalParticlesKindsForImGuiSelection)
                            if (ParticleKindForImGuiSelectionObject.GraphicData.Selected == true)
                                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->RemoveParticlesWithChosenParticleKindId(ParticleKindForImGuiSelectionObject.ParticleKindId, NumberOfParticlesToSub[0]);

                    if (ImGui::Button("REMOVE ALL PARTICLES") == true)
                        for (const auto &ParticleKindForImGuiSelectionObject: LocalParticlesKindsForImGuiSelection)
                            if (ParticleKindForImGuiSelectionObject.GraphicData.Selected == true)
                                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->RemoveAllParticlesWithChosenParticleKindId(ParticleKindForImGuiSelectionObject.ParticleKindId);

                    if (ImGui::Button("REMOVE ALL RNA PARTICLES ") == true)
                        CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->RemoveAllRNAParticles();
                    if (ImGui::Button("REMOVE ALL tRNA PARTICLES ") == true)
                        CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->RemoveAlltRNAParticles();
                    if (ImGui::Button("REMOVE ALL mRNA PARTICLES ") == true)
                        CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->RemoveAllmRNAParticles();
                    if (ImGui::Button("REMOVE ALL rRNA PARTICLES ") == true)
                        CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->RemoveAllrRNAParticles();
                }
            }
        }
        CATCH("executing types of visibility menu");
    }

    static void AtomKindsMenu()
    {
        try
        {
            if (ImGui::CollapsingHeader("Atoms Kinds", ImGuiTreeNodeFlags_DefaultOpen))
            {
                bool ChangeColor = false;
                for (auto &AtomsKind: ParticlesKindsManagerObject.AtomsKindsGraphicData)
                {
                    if (ImGui::ColorEdit3(string(AtomsKind.Name + " Atom Color").c_str(), (float *) &AtomsKind.ColorVmathVec3) == true)
                    {
                        AtomsKind.Color = CellEngineUseful::GetVector3FormVMathVec3ForColor(AtomsKind.ColorVmathVec3);
                        ChangeColor = true;
                    }
                }
                if (ChangeColor == true)
                    FOR_EACH_SECTOR_IN_XYZ_ONLY
                        for (auto& ParticleObject : CellEngineDataFileObjectPointer->GetParticles()[ParticleSectorXIndex][ParticleSectorYIndex][ParticleSectorZIndex].Particles | views::values)
                            for (auto& AtomObject : ParticleObject.ListOfAtoms)
                                AtomObject.AtomColor = ParticlesKindsManagerObject.GetGraphicAtomKindDataFromAtomName(AtomObject.Name[0])->Color;
            }
        }
        CATCH("executing atoms kinds menu");
    }

    static void TypeOfGeneratedColorsMenu()
    {
        try
        {
            if (ImGui::CollapsingHeader("Type of generated colors", ImGuiTreeNodeFlags_DefaultOpen))
            {
                static int MakeColorsTypeData = static_cast<int>(CellEngineConfigDataObject.MakeColorsTypeObject);
                ImGui::RadioButton("Draw Color For Every Atom", &MakeColorsTypeData, 1);
                ImGui::RadioButton("Draw Color For Every Particle Kind", &MakeColorsTypeData, 2);
                ImGui::RadioButton("Draw Random Color For Every Particle Kind", &MakeColorsTypeData, 3);
                ImGui::RadioButton("Draw Random Color For Every Unique Particle", &MakeColorsTypeData, 4);
                CellEngineConfigDataObject.MakeColorsTypeObject = static_cast<CellEngineConfigData::MakeColorsType>(MakeColorsTypeData);
            }
        }
        CATCH("executing types of generated colors menu");
    }

    static void VoxelSimulationSpaceParametersMenu(CellEngineOpenGLVisualiserOfVoxelSimulationSpace* CellEngineOpenGLVoxelSimulationSpaceVisualiserObjectPointer, int DrawSpaceStartXYZ[3], int DrawSpaceStepsXYZ[3], int DrawSpaceSizesXYZ[3], const UnsignedInt StringLength)
    {
        try
        {
            CellEngineOpenGLVoxelSimulationSpaceVisualiserObjectPointer->SetVoxelSpaceSelection(DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceStepsXYZ[0], DrawSpaceStepsXYZ[1], DrawSpaceStepsXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);

            ImGui::Checkbox("Draw empty voxels", &CellEngineOpenGLVoxelSimulationSpaceVisualiserObjectPointer->DrawEmptyVoxels);

            static int TypeOfDrawingVoxelSpace = static_cast<int>(CellEngineOpenGLVoxelSimulationSpaceVisualiserObjectPointer->SpaceDrawingType);
            ImGui::RadioButton("Draw Voxel Space FULL", &TypeOfDrawingVoxelSpace, 1);
            ImGui::RadioButton("Draw Voxel Space SELECTED", &TypeOfDrawingVoxelSpace, 2);
            CellEngineOpenGLVoxelSimulationSpaceVisualiserObjectPointer->SpaceDrawingType = static_cast<CellEngineOpenGLVisualiserOfVoxelSimulationSpace::VoxelSpaceDrawingTypes>(TypeOfDrawingVoxelSpace);

            if (CellEngineOpenGLVoxelSimulationSpaceVisualiserObjectPointer->SpaceDrawingType == CellEngineOpenGLVisualiserOfVoxelSimulationSpace::VoxelSpaceDrawingTypes::DrawVoxelSpaceFull)
                CellEngineOpenGLVoxelSimulationSpaceVisualiserObjectPointer->SetVoxelSpaceSelection(0, 0, 0, 64, 64, 64, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension);
            else
            if (CellEngineOpenGLVoxelSimulationSpaceVisualiserObjectPointer->SpaceDrawingType == CellEngineOpenGLVisualiserOfVoxelSimulationSpace::VoxelSpaceDrawingTypes::DrawVoxelSpaceSelected)
                CellEngineOpenGLVoxelSimulationSpaceVisualiserObjectPointer->SetVoxelSpaceSelection(DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceStepsXYZ[0], DrawSpaceStepsXYZ[1], DrawSpaceStepsXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);

            ImGui::Text("");

            static int SelectedSpaceStartParametersDrawTypesIndex = static_cast<int>(CellEngineConfigDataObject.SelectedSpaceStartParametersDrawTypesObject);
            ImGui::RadioButton("Draw Selected Space From Center", &SelectedSpaceStartParametersDrawTypesIndex, 1);
            ImGui::RadioButton("Draw Selected Space From Corner", &SelectedSpaceStartParametersDrawTypesIndex, 2);
            CellEngineConfigDataObject.SelectedSpaceStartParametersDrawTypesObject = static_cast<CellEngineConfigData::SelectedSpaceStartParametersDrawTypes>(SelectedSpaceStartParametersDrawTypesIndex);

            if (ImGui::Button(AlignString("SAVE MOUSE POSITION", StringLength).c_str()) == true)
            {
                CellEngineOpenGLVoxelSimulationSpaceVisualiserObjectPointer->SaveVoxelPositionChosenByMouse();

                const auto TempStartPos = CellEngineOpenGLVoxelSimulationSpaceVisualiserObjectPointer->GetStartPositions();
                DrawSpaceStartXYZ[0] = static_cast<int>(get<0>(TempStartPos));
                DrawSpaceStartXYZ[1] = static_cast<int>(get<1>(TempStartPos));
                DrawSpaceStartXYZ[2] = static_cast<int>(get<2>(TempStartPos));
            }
        }
        CATCH("modification of voxel simulation space parameters ")
    }

    static void OftenOperationsVoxelSimulationSpaceParametersMenu(int DrawSpaceStartXYZ[3], int DrawSpaceStepsXYZ[3], int DrawSpaceSizesXYZ[3], const UnsignedInt StringLength)
    {
        try
        {
            if (ImGui::Button(AlignString("READ GENES", StringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->ReadGenes();
            if (ImGui::Button(AlignString("FIND INTER GENES", StringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->FindInterGenesSequences();

            if (ImGui::Button(AlignString("ADD ILLINOIS DATA", StringLength).c_str()) == true)
            {
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->ReadAllIllinoisDataFromFiles();
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->ReadGenomeSequenceFromFile(CellEngineConfigDataObject.DNAPaired);
            }
            if (ImGui::Button(AlignString("READ ILLINOIS CHEMICAL REACTIONS", StringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->ReadChemicalReactionsFromFiles();
            if (ImGui::Button(AlignString("READ UPDATED ILLINOIS CHEMICAL REACTIONS", StringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->ReadNewChemicalReactionsFromFiles();

            if (ImGui::Button(AlignString("ADD SPECIAL PARTICLE KINDS", StringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->AddSpecialParticlesKinds();
            if (ImGui::Button(AlignString("ADD PARTICLE KINDS", StringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->AddParticlesKinds();
            if (ImGui::Button(AlignString("ADD CHEMICAL REACTIONS", StringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->AddChemicalReactions();
            if (ImGui::Button(AlignString("ADD TEST CHEMICAL REACTIONS", StringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->AddTestChemicalReactions();
            if (ImGui::Button(AlignString("CLEAR SELECTED SPACE", StringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->ClearSelectedSpace(DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceStepsXYZ[0], DrawSpaceStepsXYZ[1], DrawSpaceStepsXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);
            if (ImGui::Button(AlignString("ADD RANDOM PARTICLES", StringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateRandomParticlesInSelectedSpace(10, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceStepsXYZ[0], DrawSpaceStepsXYZ[1], DrawSpaceStepsXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);
            if (ImGui::Button(AlignString("ADD PLANED CUBOID PARTICLES", StringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GeneratePlanedCuboidParticlesInSelectedSpace(10, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceStepsXYZ[0], DrawSpaceStepsXYZ[1], DrawSpaceStepsXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);
            if (ImGui::Button(AlignString("ADD PLANED ELLIPSOID PARTICLES", StringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GeneratePlanedEllipsoidParticlesInSelectedSpace(10, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceStepsXYZ[0], DrawSpaceStepsXYZ[1], DrawSpaceStepsXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);

            if (ImGui::Button(AlignString("ADD ALL FOR TEST DNA REACTIONS", StringLength).c_str()) == true)
            {
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->AddParticlesKinds();
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->AddTestChemicalReactions();
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->ClearSelectedSpace(DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceStepsXYZ[0], DrawSpaceStepsXYZ[1], DrawSpaceStepsXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GeneratePlanedCuboidParticlesInSelectedSpace(10, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceStepsXYZ[0], DrawSpaceStepsXYZ[1], DrawSpaceStepsXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->ReadGenomeDataFromFile(CellEngineConfigDataObject.DNAPaired);
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->ReadGenomeSequenceFromFile(CellEngineConfigDataObject.DNAPaired);
            }
        }
        CATCH("modification of diffusion voxel simulation space parameters menu")
    }

    static void DiffusionVoxelSimulationSpaceParametersMenu(int DrawSpaceStartXYZ[3], int DrawSpaceStepsXYZ[3], int DrawSpaceSizesXYZ[3], const UnsignedInt StringLength)
    {
        try
        {
            int IDButton = 1;
            float Nothing;

            if (ImGui::CollapsingHeader("WORK", ImGuiTreeNodeFlags_DefaultOpen))
            {
                ColorButton(AlignString("START WORK", StringLength).c_str(), Nothing, 0, 0, 0, 3, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue){});
                ColorButton(AlignString("STOP WORK", StringLength).c_str(), Nothing, 0, 0, 0, 0, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue){});
            }

            if (ImGui::CollapsingHeader("DIFFUSION", ImGuiTreeNodeFlags_DefaultOpen))
            {
                ColorButton(AlignString("START DIFFUSION", StringLength).c_str(), Nothing, 0, 0, 0, 3, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue){});
                ColorButton(AlignString("STOP DIFFUSION", StringLength).c_str(), Nothing, 0, 0, 0, 0, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue){});

                ColorButton(AlignString("MAKE ONE STEP OF DIFFUSION FOR RANGE OF PARTICLES", StringLength).c_str(), Nothing, 0, 0, 0, 8, IDButton, [DrawSpaceStartXYZ, DrawSpaceSizesXYZ](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateOneStepOfDiffusionForSelectedRangeOfParticles(10, 0, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);
                });

                constexpr UnsignedInt AdditionalSpaceBoundFactor = 20;
                constexpr double MultiplyElectricChargeFactor = 100;

                ColorButton(AlignString("MAKE ONE STEP OF DIFFUSION FOR SELECTED SPACE", StringLength).c_str(), Nothing, 0, 0, 0, 8, IDButton, [DrawSpaceStartXYZ, DrawSpaceSizesXYZ](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateOneStepOfDiffusionForSelectedSpaceForExecutionInThreads(nullptr, true, 0, 0, 0, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);
                });

                ColorButton(AlignString("MAKE ONE STEP OF ELECTRIC DIFFUSION FOR RANGE OF PARTICLES - FCP", StringLength).c_str(), Nothing, 0, 0, 0, 9, IDButton, [DrawSpaceStartXYZ, DrawSpaceSizesXYZ](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateOneStepOfElectricDiffusionForSelectedRangeOfParticles(TypesOfLookingForParticlesInProximity::FromChosenParticleAsCenter, AdditionalSpaceBoundFactor, MultiplyElectricChargeFactor, 19, 0, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);
                });
                ColorButton(AlignString("MAKE ONE STEP OF ELECTRIC DIFFUSION FOR RANGE OF PARTICLES - ISS", StringLength).c_str(), Nothing, 0, 0, 0, 9, IDButton, [DrawSpaceStartXYZ, DrawSpaceSizesXYZ](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateOneStepOfElectricDiffusionForSelectedRangeOfParticles(TypesOfLookingForParticlesInProximity::InChosenSectorOfSimulationSpace, AdditionalSpaceBoundFactor, MultiplyElectricChargeFactor, 19, 0, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);
                });

                ColorButton(AlignString("MAKE ONE STEP OF ELECTRIC DIFFUSION FOR SELECTED SPACE", StringLength).c_str(), Nothing, 0, 0, 0, 9, IDButton, [DrawSpaceStartXYZ, DrawSpaceSizesXYZ](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateOneStepOfElectricDiffusionForSelectedSpace(TypesOfLookingForParticlesInProximity::InChosenSectorOfSimulationSpace, AdditionalSpaceBoundFactor, MultiplyElectricChargeFactor, 19, 0, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);
                });

                ColorButton(AlignString("MAKE ONE STEP OF DIFFUSION NOT IN BOUNDS FOR SELECTED BIG PART OF CELL", StringLength).c_str(), Nothing, 0, 0, 0, 3, IDButton, [DrawSpaceStartXYZ, DrawSpaceSizesXYZ](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateNStepsOfDiffusionForBigPartOfCellSpace(false, CellEngineConfigDataObject.SizeOfBigPartOfTheCellMultiplyFactor, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2], CellEngineConfigDataObject.NumberOfStepsInSimulationOutside);
                });
                ColorButton(AlignString("MAKE ONE STEP OF DIFFUSION NOT IN BOUNDS FOR WHOLE CELL SPACE", StringLength).c_str(), Nothing, 0, 0, 0, 3, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateNStepsOfDiffusionForWholeCellSpace(nullptr, false, 0, 0, 0, 32, 32, 32, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.NumberOfStepsInSimulationOutside);
                });

                ColorButton(AlignString("MAKE ONE STEP OF DIFFUSION IN BOUNDS FOR SELECTED BIG PART OF CELL", StringLength).c_str(), Nothing, 0, 0, 0, 3, IDButton, [DrawSpaceSizesXYZ, DrawSpaceStartXYZ](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateNStepsOfDiffusionForBigPartOfCellSpace(true, CellEngineConfigDataObject.SizeOfBigPartOfTheCellMultiplyFactor, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2], CellEngineConfigDataObject.NumberOfStepsInSimulationOutside);
                });
                ColorButton(AlignString("MAKE ONE STEP OF DIFFUSION IN BOUNDS FOR WHOLE CELL SPACE", StringLength).c_str(), Nothing, 0, 0, 0, 3, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateNStepsOfDiffusionForWholeCellSpace(nullptr, true, 0, 0, 0, 32, 32, 32, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.NumberOfStepsInSimulationOutside);
                });
            }
        }
        CATCH("modification of diffusion operations voxel simulation space parameters menu")
    }

    static void MenuChemicalReactions(ImGuiWindowFlags WindowFlags, const bool& ModifiableWindow, const int DrawSpaceStartXYZ[], const int DrawSpaceSizesXYZ[], bool* OpenMenuChemicalReactionsWindow)
    {
        try
        {
            constexpr UnsignedInt StringLength = 90;
            constexpr UnsignedInt PrefixStringLength = 0;

            if (ModifiableWindow == false)
                ImGui::Begin("Chemical ChemicalReactions Menu", nullptr, WindowFlags);
            else
                ImGui::Begin("Chemical ChemicalReactions Menu");

            ImGui::Text("CHOOSE REACTION");

            if (ImGui::Button(AlignString("ONLY FIND PARTICLES NR = 0", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(0, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);

            ImGui::Text("R1:");

            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-STD ONLY WITH SEQ NR = 1101", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(1101, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);

            ImGui::Text("CUT-LINK1:");

            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-CUT 1 SEQ NR = 10", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(10, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);
            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-LINK 1 SEQ NR = 20", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(20, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);

            ImGui::Text("CUT-LINK2a:");

            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-CUT 2 SEQ SHIFT 3 10 NR = 40", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(40, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);
            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-CUT 2 SEQ SHIFT 7 3 NR = 41", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(41, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);
            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-LINK 2 SEQ COMPLEMENT NR = 61", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(61, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);

            ImGui::Text("CUT-LINK2a:");

            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-CUT 2 SEQ SHIFT 3 10 NR = 42", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(42, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);
            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-LINK 2 SEQ COMPLEMENT NR = 62", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(62, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);

            ImGui::Text("LINK ALL:");

            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-LINK 2 ANY COMPLEMENT NR = 70", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(70, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);

            ImGui::Text("CUT-LINK CRISPER 1:");

            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-CUT CRISPER 1 NR = 100", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(100, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);
            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-LINK 1 ANY NR = 30", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(30, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);

            ImGui::Text("CUT-LINK CRISPER 2:");

            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-CUT CRISPER 2 NR = 110", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(110, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);
            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-LINK 2 ANY EQU SAME NR = 80", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(80, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);

            ImGui::Text("TRANSCRIPTION:");

            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-POLYMERASE DNA START SEQ SPACE NR = 150", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(150, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);
            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-POLYMERASE DNA CONTINUE SPACE NR = 160", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(160, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);

            ImGui::Text("TRANSLATION:");

            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-RIBOSOME RNA START SEQ SPACE NR = 170", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(170, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);
            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-RIBOSOME RNA CONTINUE SPACE NR = 180", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(180, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);

            ImGui::Text("CLOSE TEST REACTIONS WINDOW:");

            if (ImGui::Button(AlignString("CLOSE TEST REACTIONS WINDOW", StringLength, PrefixStringLength).c_str()) == true)
                *OpenMenuChemicalReactionsWindow = false;

            ImGui::End();
        }
        CATCH("executing menu chemical reactions");
    }

    static void ReactionsVoxelSimulationSpaceParametersMenu(int DrawSpaceStartXYZ[3], int DrawSpaceStepsXYZ[3], int DrawSpaceSizesXYZ[3], const UnsignedInt StringLength, const ImGuiWindowFlags WindowFlags, const bool ModifiableWindow)
    {
        try
        {
            if (ImGui::CollapsingHeader("REACTIONS", ImGuiTreeNodeFlags_DefaultOpen))
            {
                int IDButton = 1;
                float Nothing;

                ColorButton(AlignString("MAKE ONE RANDOM REACTION FOR SELECTED SPACE", StringLength).c_str(), Nothing, 0, 0, 0, 3, IDButton, [DrawSpaceStartXYZ, DrawSpaceSizesXYZ](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateOneRandomReactionForSelectedSpace(DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2], true);
                });

                ColorButton(AlignString("MAKE ONE STEP OF RANDOM REACTIONS FOR SELECTED BIG PART OF CELL", StringLength).c_str(), Nothing, 0, 0, 0, 3, IDButton, [DrawSpaceStartXYZ, DrawSpaceSizesXYZ](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateNStepsOfOneRandomReactionForBigPartOfCellSpace(CellEngineConfigDataObject.SizeOfBigPartOfTheCellMultiplyFactor, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2], CellEngineConfigDataObject.NumberOfStepsInSimulationOutside);
                });

                ColorButton(AlignString("MAKE ONE STEP OF RANDOM REACTIONS FOR WHOLE CELL SPACE", StringLength).c_str(), Nothing, 0, 0, 0, 6, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateNStepsOfOneRandomReactionForWholeCellSpace(0, 0, 0, 32, 32, 32, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.NumberOfStepsInSimulationOutside);
                });
                ColorButton(AlignString("MAKE ONE STEP OF CHOSEN REACTIONS FOR WHOLE CELL SPACE", StringLength).c_str(), Nothing, 0, 0, 0, 6, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateNStepsOfOneChosenReactionForWholeCellSpace(10, 0, 0, 0, 32, 32, 32, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.NumberOfStepsInSimulationOutside);
                });

                ImGui::Text("");

                if (ImGui::Button(AlignString("PRINT CHEMICAL REACTIONS", StringLength).c_str()) == true)
                    ChemicalReactionsManagerObject.PrintChemicalReactions();

                static bool OpenMenuChemicalReactionsWindow = false;
                if (ImGui::Button(AlignString("CHOOSE CHEMICAL REACTION", StringLength).c_str()) == true)
                    OpenMenuChemicalReactionsWindow = true;

                if (OpenMenuChemicalReactionsWindow == true)
                    MenuChemicalReactions(WindowFlags, ModifiableWindow, DrawSpaceStartXYZ, DrawSpaceSizesXYZ, &OpenMenuChemicalReactionsWindow);
            }
        }
        CATCH("modification of reactions operations voxel simulation space parameters menu")
    }

    // [VOXEL THREADS 2026-12] NEW: result of the last check of consistency started from the menu (-1 = not checked since the last execution started from the menu).
    // Kept in a function, so the buttons of the menu and the text under them use the same value.
    static long long& ErrorsOfLastConsistencyCheckOfVoxelSpaceBlocks()
    {
        static long long ErrorsOfLastConsistencyCheck = -1;

        return ErrorsOfLastConsistencyCheck;
    }

    // [VOXEL THREADS 2026-12] NEW: title of the group and the warnings - the new buttons must not be mixed with the former buttons of threads, which work on copies of particles
    static void PrintWarningsOfVoxelSpaceBlocksSimulationMenu()
    {
        const ImVec4 WarningColor(1.0f, 0.8f, 0.2f, 1.0f);

        ImGui::Separator();
        ImGui::Text("NEW: SIMULATION IN VOXEL SPACE BLOCKS (C++ THREADS, NO MUTEXES)");
        ImGui::Text("Steps = Steps Outside * Steps Inside, type of simulation as above.");
        ImGui::TextColored(WarningColor, "Do not mix with the former buttons above:");
        ImGui::TextColored(WarningColor, "- after former START press former GATHER before using these,");
        ImGui::TextColored(WarningColor, "- after SEND (NEW) press GATHER (NEW) before other buttons.");
        ImGui::NewLine();
    }

    // [VOXEL THREADS 2026-12] NEW: number of threads, minimal size of a block, seed and the options of the algorithm (kept in VoxelSpaceBlocksOptions between frames)
    static void DrawOptionsOfVoxelSpaceBlocksSimulationMenu(VoxelSpaceBlocksParallelExecutionOptions& Options)
    {
        static_assert(sizeof(UnsignedInt) == sizeof(ImU64) && sizeof(std::uint64_t) == sizeof(ImU64), "options are edited as ImGuiDataType_U64");

        // number of worker threads - at most the number of thread objects created by CreateSimulationSpaceForParallelExecution
        const UnsignedInt NumberOfThreadObjects = CellEngineConfigDataObject.NumberOfXParallelTasksInSimulation * CellEngineConfigDataObject.NumberOfYParallelTasksInSimulation * CellEngineConfigDataObject.NumberOfZParallelTasksInSimulation;
        const UnsignedInt MinimalNumberOfWorkerThreads = 0;
        ImGui::Text("Number Of Threads (0 = all %llu thread objects from configuration)", static_cast<unsigned long long>(NumberOfThreadObjects));
        ImGui::DragScalar("Threads##VoxelSpaceBlocks", ImGuiDataType_U64, &Options.NumberOfWorkerThreads, 0.1f, &MinimalNumberOfWorkerThreads, &NumberOfThreadObjects, "%llu", ImGuiSliderFlags_AlwaysClamp);

        const UnsignedInt MinimalSizeOfBlockLowerLimit = 0, MinimalSizeOfBlockUpperLimit = 1024;
        ImGui::Text("Minimal Size Of Block (0 = sector; rounded up to multiple of sector)");
        ImGui::DragScalar("Block##VoxelSpaceBlocks", ImGuiDataType_U64, &Options.MinimalSizeOfBlock, 1.0f, &MinimalSizeOfBlockLowerLimit, &MinimalSizeOfBlockUpperLimit, "%llu", ImGuiSliderFlags_AlwaysClamp);

        ImGui::Text("Seed (0 = random; same seed + block = same result for any threads)");
        ImGui::InputScalar("Seed##VoxelSpaceBlocks", ImGuiDataType_U64, &Options.Seed);

        ImGui::Checkbox("DNA, RNA, linked, special reactions in serial phase##VoxelSpaceBlocks", &Options.NucleicAcidsAndLinkedParticlesReactionsInSerialPhase);
        ImGui::Checkbox("Gather particles after every execution (to draw them)##VoxelSpaceBlocks", &Options.GatherParticlesToMainContainerAfterExecution);
        ImGui::Checkbox("Pin threads to CPUs##VoxelSpaceBlocks", &Options.PinWorkerThreadsToCPUs);
        ImGui::Checkbox("Join reactions statistics after every execution##VoxelSpaceBlocks", &Options.JoinReactionsStatisticsAfterExecution);
        ImGui::Checkbox("Check consistency after every execution (slow)##VoxelSpaceBlocks", &Options.CheckConsistencyOfVoxelSpaceAfterExecution);
        ImGui::Checkbox("Print statistics of every execution to log##VoxelSpaceBlocks", &Options.PrintStatistics);
        ImGui::NewLine();
    }

    // [VOXEL THREADS 2026-12] NEW: buttons of the algorithm - one button is enough for a normal execution: it sends particles to blocks, makes all steps and gathers them back
    // (when "Gather particles after every execution" is on). SEND and GATHER are for executions with particles kept in blocks between executions (option switched off).
    static void DrawButtonsOfVoxelSpaceBlocksSimulationMenu(const UnsignedInt StringLength, int& IDButton)
    {
        float Nothing;

        ColorButton(AlignString("MAKE N STEPS IN VOXEL SPACE BLOCKS IN THREADS (NEW)", StringLength).c_str(), Nothing, 0, 0, 0, 4, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
        {
            CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateNStepsOfSimulationInVoxelSpaceBlocksInThreads(CellEngineConfigDataObject.NumberOfStepsInSimulationOutside, CellEngineConfigDataObject.NumberOfStepsInSimulationInside);
            ErrorsOfLastConsistencyCheckOfVoxelSpaceBlocks() = -1;
        });
        ColorButton(AlignString("SEND PARTICLES TO VOXEL SPACE BLOCKS (NEW)", StringLength).c_str(), Nothing, 0, 0, 0, 4, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
        {
            CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->SendParticlesFromMainContainerToVoxelSpaceBlocks();
        });
        ColorButton(AlignString("GATHER PARTICLES FROM VOXEL SPACE BLOCKS (NEW)", StringLength).c_str(), Nothing, 0, 0, 0, 4, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
        {
            CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GatherParticlesFromVoxelSpaceBlocksToMainContainer();
        });
    }

    // [VOXEL THREADS 2026-12] NEW: button of the debug check of voxels and particles with the number of errors of the last check under it
    static void DrawCheckConsistencyButtonOfVoxelSpaceBlocksSimulationMenu(const UnsignedInt StringLength, int& IDButton)
    {
        float Nothing;

        ColorButton(AlignString("CHECK CONSISTENCY OF VOXEL SPACE AND PARTICLES (NEW)", StringLength).c_str(), Nothing, 0, 0, 0, 4, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
        {
            ErrorsOfLastConsistencyCheckOfVoxelSpaceBlocks() = static_cast<long long>(CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->CheckConsistencyOfVoxelSpaceAndParticles(true));
        });

        if (ErrorsOfLastConsistencyCheckOfVoxelSpaceBlocks() >= 0)
            ImGui::TextColored(ErrorsOfLastConsistencyCheckOfVoxelSpaceBlocks() == 0 ? ImVec4(0.4f, 1.0f, 0.4f, 1.0f) : ImVec4(1.0f, 0.3f, 0.3f, 1.0f), "Last consistency check: %lld errors (details in log)", ErrorsOfLastConsistencyCheckOfVoxelSpaceBlocks());
    }

    // [VOXEL THREADS 2026-12] NEW: warning shown while the particles are in the blocks - then the main container is empty and nothing is drawn
    static void PrintStateOfParticlesOfVoxelSpaceBlocksSimulationMenu(const CellEngineVoxelSimulationSpace& VoxelSimulationSpaceObject)
    {
        const ImVec4 WarningColor(1.0f, 0.8f, 0.2f, 1.0f);

        if (VoxelSimulationSpaceObject.AreParticlesInVoxelSpaceBlocks() == true)
        {
            ImGui::TextColored(WarningColor, "Particles are in voxel space blocks - main container is empty.");
            ImGui::TextColored(WarningColor, "Press GATHER (NEW) to draw them and before using other buttons.");
        }
    }

    // [VOXEL THREADS 2026-12] NEW: statistics of the last execution of the algorithm (the same numbers which are printed to the log)
    static void PrintStatisticsOfLastExecutionOfVoxelSpaceBlocksSimulationMenu(const VoxelSpaceBlocksExecutionStatistics& Statistics)
    {
        const auto U = [](const UnsignedInt Value){ return static_cast<unsigned long long>(Value); };

        ImGui::NewLine();
        ImGui::Text("LAST EXECUTION: %llu steps, %llu threads, %.1f ms per step", U(Statistics.NumberOfSteps), U(Statistics.NumberOfWorkerThreads), 1000.0 * Statistics.TimeOfSimulationInSeconds / static_cast<double>(Statistics.NumberOfSteps));
        ImGui::Text("Blocks: %llu of %llux%llux%llu voxels, super block = %llu^3 blocks", U(Statistics.NumberOfBlocks), U(Statistics.SizeOfBlockX), U(Statistics.SizeOfBlockY), U(Statistics.SizeOfBlockZ), U(Statistics.BlocksInSuperBlockInEachDimension));
        ImGui::Text("Particles: before %llu, after %llu", U(Statistics.NumberOfParticlesBeforeExecution), U(Statistics.NumberOfParticlesAfterExecution));
        ImGui::Text("Migrated between blocks: %llu (far %llu)", U(Statistics.MigratedParticles), U(Statistics.FarMigratedParticles));
        ImGui::Text("Diffusion: %llu moves done of %llu tried", U(Statistics.DiffusionMovesDone), U(Statistics.DiffusionMovesTried));
        ImGui::Text("Reactions: %llu executed in %llu tried sectors", U(Statistics.ReactionsExecuted), U(Statistics.ReactionSectorsTried));
        ImGui::Text("Deferred reactions: super blocks %llu, serial phase %llu", U(Statistics.ReactionsDeferredToSuperBlocks), U(Statistics.ReactionsDeferredToSerialPhase));
        ImGui::Text("Deferred diffusion: super blocks %llu, serial phase %llu", U(Statistics.DiffusionDeferredToSuperBlocks), U(Statistics.DiffusionDeferredToSerialPhase));
        ImGui::Text("Time [s]: simulation %.3f (serial phases %.3f)", Statistics.TimeOfSimulationInSeconds, Statistics.TimeOfSerialPhasesInSeconds);
        ImGui::Text("Time [s]: sending %.3f, gathering %.3f", Statistics.TimeOfSendingParticlesInSeconds, Statistics.TimeOfGatheringParticlesInSeconds);
        ImGui::TextColored(Statistics.ErrorsCounter == 0 ? ImVec4(0.4f, 1.0f, 0.4f, 1.0f) : ImVec4(1.0f, 0.3f, 0.3f, 1.0f), "Errors: %llu, corrected centers of particles: %llu", U(Statistics.ErrorsCounter), U(Statistics.CentersCorrected));
    }

    // [VOXEL THREADS 2026-12] NEW: group of controls of the new parallel simulation of the voxel space in colored blocks (C++ threads, no mutexes).
    // Called in SimulationsVoxelSimulationSpaceParametersMenu below the former buttons of threads, which stay unchanged. Number of steps
    // (outside * inside) and type of simulation (reactions / diffusion) are taken from the controls at the top of the same menu.
    // Options are kept in VoxelSpaceBlocksOptions of the voxel simulation space object, so they stay between frames and between executions.
    // Every line of text has at most about 70 characters - the menu window is about 560 pixels wide (imgui.ini).
    static void VoxelSpaceBlocksSimulationMenu(const UnsignedInt StringLength, int& IDButton)
    {
        try
        {
            if (CellEngineDataFileObjectPointer == nullptr || CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer == nullptr)
                return;

            auto& VoxelSimulationSpaceObject = *CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer;

            PrintWarningsOfVoxelSpaceBlocksSimulationMenu();

            DrawOptionsOfVoxelSpaceBlocksSimulationMenu(VoxelSimulationSpaceObject.VoxelSpaceBlocksOptions);

            DrawButtonsOfVoxelSpaceBlocksSimulationMenu(StringLength, IDButton);
            DrawCheckConsistencyButtonOfVoxelSpaceBlocksSimulationMenu(StringLength, IDButton);

            PrintStateOfParticlesOfVoxelSpaceBlocksSimulationMenu(VoxelSimulationSpaceObject);

            if (const auto& Statistics = VoxelSimulationSpaceObject.GetStatisticsOfLastExecutionInVoxelSpaceBlocks(); Statistics.NumberOfSteps > 0)
                PrintStatisticsOfLastExecutionOfVoxelSpaceBlocksSimulationMenu(Statistics);

            ImGui::Separator();
        }
        CATCH("voxel space blocks simulation menu")
    }

    static void SimulationsVoxelSimulationSpaceParametersMenu(const UnsignedInt StringLength)
    {
        try
        {
            if (ImGui::CollapsingHeader("SIMULATIONS VOXEL SPACE", ImGuiTreeNodeFlags_DefaultOpen))
            {
                int IDButton = 1;
                float Nothing;
                ImGui::Text("");
                ImGui::Text("Number Of Simulation Steps Outside");
                ImGui::DragInt("Num Of Steps Outside", &CellEngineConfigDataObject.NumberOfStepsInSimulationOutside, 1, 1, 1000, "%d", ImGuiSliderFlags_AlwaysClamp);
                ImGui::Text("");
                ImGui::Text("Number Of Simulation Steps Inside");
                ImGui::DragInt("Num Of Steps Inside", &CellEngineConfigDataObject.NumberOfStepsInSimulationInside, 1, 1, 1000, "%d", ImGuiSliderFlags_AlwaysClamp);
                ImGui::Text("");
                ImGui::Text("Type Of Simulation");
                int TypeOfSimulation = static_cast<int>(CellEngineConfigDataObject.TypeOfSimulation);
                ImGui::RadioButton("BothReactionsAndDiffusion", &TypeOfSimulation, 1);
                ImGui::RadioButton("Only Reactions ", &TypeOfSimulation, 2);
                ImGui::RadioButton("Only Diffusion", &TypeOfSimulation, 3);
                CellEngineConfigDataObject.TypeOfSimulation = static_cast<CellEngineConfigData::TypesOfSimulation>(TypeOfSimulation);
                ImGui::Text("");

                ColorButton(AlignString("START N STEPS OF SIMULATION FOR WHOLE CELL SPACE IN THREADS", StringLength).c_str(), Nothing, 0, 0, 0, 6, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->FirstSendParticlesForThreads(false, true);
                });
                ColorButton(AlignString("MAKE N STEPS OF SIMULATION FOR WHOLE CELL SPACE IN THREADS", StringLength).c_str(), Nothing, 0, 0, 0, 6, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateNStepsOfSimulationForWholeCellSpaceInThreads(CellEngineConfigDataObject.NumberOfStepsInSimulationOutside, CellEngineConfigDataObject.NumberOfStepsInSimulationInside);
                });
                ColorButton(AlignString("GATHER PARTICLES FROM THREADS AFTER SIMULATION", StringLength).c_str(), Nothing, 0, 0, 0, 6, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GatherParticlesFromThreadsToParticlesInMainThread();
                });

                ImGui::Text("");

                ColorButton(AlignString("MAKE FULL N STEPS OF SIMULATION FOR WHOLE CELL SPACE IN THREADS", StringLength).c_str(), Nothing, 0, 0, 0, 6, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateNStepsOfSimulationWithSendingParticlesToThreadsAndGatheringParticlesToMainThreadForWholeCellSpace(CellEngineConfigDataObject.NumberOfStepsInSimulationOutside, CellEngineConfigDataObject.NumberOfStepsInSimulationInside, true);
                });

                ImGui::Text("");

                // [VOXEL THREADS 2026-12] NEW: controls and buttons of the new parallel simulation of the voxel space in colored blocks (C++ threads, no mutexes),
                // placed below the former buttons of threads (START / MAKE / GATHER / MAKE FULL) which stay unchanged - see VoxelSpaceBlocksSimulationMenu
                VoxelSpaceBlocksSimulationMenu(StringLength, IDButton);

                ImGui::NewLine();

                ColorButton(AlignString("CHECK PARTICLES CENTERS", StringLength).c_str(), Nothing, 0, 0, 0, 6, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->CheckParticlesCenters(false);
                });
                ColorButton(AlignString("CHECK PARTICLES CANCELLED STILL IN VOXEL SPACE", StringLength).c_str(), Nothing, 0, 0, 0, 6, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->CheckCancelledParticlesIndexes();
                });
                ColorButton(AlignString("CHECK IF PARTICLES FORMER EXISTED STILL IN VOXEL SPACE", StringLength).c_str(), Nothing, 0, 0, 0, 6, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->CheckFormerExistedParticlesIndexes();
                });
            }
        }
        CATCH("modification of simulations operations voxel simulation space parameters menu")
    }

    static void DNARandomGeneratorVoxelSimulationSpaceParametersMenu(const UnsignedInt StringLength)
    {
        try
        {
            if (ImGui::CollapsingHeader("RANDOM DNA GENERATOR", ImGuiTreeNodeFlags_DefaultOpen))
            {
                int IDButton = 1;
                float Nothing;

                // [CHROMOSOME 2026-12] ADDED - the new generator of the chromosome. It builds the whole circular chromosome off the lattice
                // first, as a self avoiding fractal globule of beads of 10 base pairs with a persistence length of tens of nanometres, and
                // only then draws it into the voxel space. The four buttons below it are the old walk and they are left untouched.
                ColorButton(AlignString("GENERATE CHROMOSOME - NUCLEOTIDES OR BEADS (NEW)", StringLength).c_str(), Nothing, 0, 0, 0, 3, IDButton, [](float& VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateChromosomeOfWholeCell(0, true, 777);
                });

                ColorButton(AlignString("GENERATE RANDOM DNA 1 RANDOM TURN", StringLength).c_str(), Nothing, 0, 0, 0, 3, IDButton, [](float& VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateRandomDNAInWholeCell1or2RandomTurn(0, CellEngineConfigDataObject.SimulationSpaceSelectionStartXPos + 3, CellEngineConfigDataObject.SimulationSpaceSelectionStartYPos, CellEngineConfigDataObject.SimulationSpaceSelectionStartZPos, 1, 1, 1, 1, 1, 1, 1, 1, false);
                });
                ColorButton(AlignString("GENERATE RANDOM DNA 2 RANDOM TURN", StringLength).c_str(), Nothing, 0, 0, 0, 3, IDButton, [](float& VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateRandomDNAInWholeCell1or2RandomTurn(0, CellEngineConfigDataObject.SimulationSpaceSelectionStartXPos + 3, CellEngineConfigDataObject.SimulationSpaceSelectionStartYPos, CellEngineConfigDataObject.SimulationSpaceSelectionStartZPos, 1, 1, 1, 1, 1, 1, 1, 1, true);
                });
                ColorButton(AlignString("GENERATE RANDOM DNA 1 VERTICAL", StringLength).c_str(), Nothing, 0, 0, 0, 3, IDButton, [](float& VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateRandomDNAInWholeCell1or2Vertical(0, CellEngineConfigDataObject.SimulationSpaceSelectionStartXPos + 3, CellEngineConfigDataObject.SimulationSpaceSelectionStartYPos, CellEngineConfigDataObject.SimulationSpaceSelectionStartZPos, 1, 1, 1, 1, 1, 1, 1, 1, false);
                });
                ColorButton(AlignString("GENERATE RANDOM DNA 2 VERTICAL", StringLength).c_str(), Nothing, 0, 0, 0, 3, IDButton, [](float& VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateRandomDNAInWholeCell1or2Vertical(0, CellEngineConfigDataObject.SimulationSpaceSelectionStartXPos + 3, CellEngineConfigDataObject.SimulationSpaceSelectionStartYPos, CellEngineConfigDataObject.SimulationSpaceSelectionStartZPos, 2, 2, 2, 2, 2, 2, 2, 2, true);
                });


                if (ImGui::Button(AlignString("TRUE RANDOM GENERATOR SEED DEVICE", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->RandomGeneratorSetSeedByRandomDevice();
                if (ImGui::Button(AlignString("TRUE RANDOM GENERATOR SEED TIME", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->RandomGeneratorSetSeedByTime();
                if (ImGui::Button(AlignString("SAVE GENOME TO FILE", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->SaveGenomeDataToFile(2);
                if (ImGui::Button(AlignString("READ GENOME DATA FROM FILE", StringLength).c_str()) == true)
                {
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->ReadGenomeDataFromFile(CellEngineConfigDataObject.DNAPaired);
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->ReadGenomeSequenceFromFile(CellEngineConfigDataObject.DNAPaired);
                }
                if (ImGui::Button(AlignString("TEST GENOME DATA FROM FILE", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->TestGeneratedGenomeCorrectness(2);

                if (ImGui::Button(AlignString("TEST GENOME PROMOTERS FINDER ALGORITHMS", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->TestDifferentKindsOfPromotersFindingsAndTerminatorsFindingsAlgorithms();
            }
        }
        CATCH("modification of random dna generator operations voxel simulation space parameters menu")
    }

    static void RandomParticlesGeneratorVoxelSimulationSpaceParametersMenu(const UnsignedInt StringLength)
    {
        try
        {
            if (ImGui::CollapsingHeader("RANDOM PARTICLES GENERATOR"))
            {
                if (ImGui::Button(AlignString("SHOW ALL PARTICLES KINDS", StringLength).c_str()) == true)
                    ParticlesKindsManagerObject.PrintAllParticleKinds();
                if (ImGui::Button(AlignString("SHOW NUMBER OF PARTICLES TYPES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->PrintNumberOfParticlesForAllMainTypesOfParticles();
                if (ImGui::Button(AlignString("UPDATE SEQUENCE", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->UpdateSequence(ParticlesTypes::mRNA);
                if (ImGui::Button(AlignString("CLEAR VOXEL SPACE AND PARTICLES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->ClearVoxelSpaceAndParticles();
                if (ImGui::Button(AlignString("CLEAR DNA PARTICLES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->EraseAllDNAParticles();

                // [PHASES 2026-12] ADDED - the two choices which decide what the generation does, above the buttons which use them
                const char *TypeOfGenerationOfMembraneBilayerComboBoxItems[] = { "Membrane without lipid particles - cell not sealed", "Membrane as one leaflet of lipids", "Membrane as two leaflets of lipids - physically closest", "Membrane with the whole 5 nm shell filled - 13x too many lipids" };
                static int TypeOfGenerationOfMembraneBilayerComboBoxItemsIndex = static_cast<int>(CellEngineConfigDataObject.TypeOfGenerationOfMembraneBilayer);
                ImGui::Combo(" Type Of Generation Of Membrane Bilayer", &TypeOfGenerationOfMembraneBilayerComboBoxItemsIndex, TypeOfGenerationOfMembraneBilayerComboBoxItems, IM_ARRAYSIZE(TypeOfGenerationOfMembraneBilayerComboBoxItems));
                CellEngineConfigDataObject.TypeOfGenerationOfMembraneBilayer = static_cast<CellEngineConfigData::TypesOfGenerationOfMembraneBilayer>(TypeOfGenerationOfMembraneBilayerComboBoxItemsIndex);

                // [COMPLEXES 2026-12] ADDED - whether the 26 macromolecular complexes are formed in one step or through the 180 bimolecular
                // associations and 154 intermediates of the assembly pathway. It chooses which FILE OF REACTIONS is read, so it takes effect
                // when READ NEW CHEMICAL REACTIONS FROM FILES is pressed, and not at the next generation of particles. Measured: the file
                // without complexes adds 4 kinds and 24 reactions, Ver1 adds 157 kinds and 50 reactions, Ver2 adds 311 kinds and 204.
                const char *TypeOfGenerationOfComplexesOfProteinsComboBoxItems[] = { "Without complexes - Syn3A_updated.xml (308 species, 356 reactions)", "Complexes in one step from subunits - Syn3A_updated_Ver1.xml (461 species, 382 reactions)", "Complexes step by step with 154 intermediates - Syn3A_updated_Ver2.xml (615 species, 536 reactions)" };
                static int TypeOfGenerationOfComplexesOfProteinsComboBoxItemsIndex = static_cast<int>(CellEngineConfigDataObject.TypeOfGenerationOfComplexesOfProteins);
                ImGui::Combo(" Type Of Generation Of Complexes Of Proteins", &TypeOfGenerationOfComplexesOfProteinsComboBoxItemsIndex, TypeOfGenerationOfComplexesOfProteinsComboBoxItems, IM_ARRAYSIZE(TypeOfGenerationOfComplexesOfProteinsComboBoxItems));
                CellEngineConfigDataObject.TypeOfGenerationOfComplexesOfProteins = static_cast<CellEngineConfigData::TypesOfGenerationOfComplexesOfProteins>(TypeOfGenerationOfComplexesOfProteinsComboBoxItemsIndex);

                ImGui::TextUnformatted(AlignString("FILE READ BY \"READ NEW CHEMICAL REACTIONS FROM FILES\": " + CellEngineIllinoisDataCreator::GetNameOfFileOfReactionsForCurrentTypeOfSpace(), StringLength).c_str());

                // [TRANSPORT 2026-12] ADDED - where a reaction that crosses the membrane may happen. Tested after the particles of the
                // reaction have been chosen, so GetAllPossibleReactionsFromParticlesInProximity is untouched.
                const char *TypeOfTransportThroughMembraneComboBoxItems[] = { "Transport anywhere on the boundary - as before", "Transport only where the particles are in the membrane", "Transport only through a complex that crosses the bilayer" };
                static int TypeOfTransportThroughMembraneComboBoxItemsIndex = static_cast<int>(CellEngineConfigDataObject.TypeOfTransportThroughMembrane);
                ImGui::Combo(" Type Of Transport Through Membrane", &TypeOfTransportThroughMembraneComboBoxItemsIndex, TypeOfTransportThroughMembraneComboBoxItems, IM_ARRAYSIZE(TypeOfTransportThroughMembraneComboBoxItems));
                CellEngineConfigDataObject.TypeOfTransportThroughMembrane = static_cast<CellEngineConfigData::TypesOfTransportThroughMembrane>(TypeOfTransportThroughMembraneComboBoxItemsIndex);

                // [SOURCE OF PROMOTERS 2026-12] ADDED - where the promoters and the terminators come from. The finder of sequences of the
                // genome which the project already had ALWAYS runs, whatever is chosen here, so basic recognition never depends on this.
                const char *TypeOfSourceOfPromotersAndTerminatorsComboBoxItems[] = { "Only the finder of sequences of the genome - as before", "Finder and the measured table of operons, every row verified against the genome", "Finder, table, and the predictor where the table has no measured -10", "Finder and table, the predictor only as a cross check that reports disagreement" };
                static int TypeOfSourceOfPromotersAndTerminatorsComboBoxItemsIndex = static_cast<int>(CellEngineConfigDataObject.TypeOfSourceOfPromotersAndTerminators);
                ImGui::Combo(" Type Of Source Of Promoters And Terminators", &TypeOfSourceOfPromotersAndTerminatorsComboBoxItemsIndex, TypeOfSourceOfPromotersAndTerminatorsComboBoxItems, IM_ARRAYSIZE(TypeOfSourceOfPromotersAndTerminatorsComboBoxItems));
                CellEngineConfigDataObject.TypeOfSourceOfPromotersAndTerminators = static_cast<CellEngineConfigData::TypesOfSourceOfPromotersAndTerminators>(TypeOfSourceOfPromotersAndTerminatorsComboBoxItemsIndex);

                const char *TypeOfClearingOfSpaceBeforeGenerationComboBoxItems[] = { "Clear everything before generating", "Keep the chromosome and clear the rest", "Clear nothing - add to what is there" };
                static int TypeOfClearingOfSpaceBeforeGenerationComboBoxItemsIndex = static_cast<int>(CellEngineConfigDataObject.TypeOfClearingOfSpaceBeforeGeneration);
                ImGui::Combo(" Type Of Clearing Of Space Before Generation", &TypeOfClearingOfSpaceBeforeGenerationComboBoxItemsIndex, TypeOfClearingOfSpaceBeforeGenerationComboBoxItems, IM_ARRAYSIZE(TypeOfClearingOfSpaceBeforeGenerationComboBoxItems));
                CellEngineConfigDataObject.TypeOfClearingOfSpaceBeforeGeneration = static_cast<CellEngineConfigData::TypesOfClearingOfSpaceBeforeGeneration>(TypeOfClearingOfSpaceBeforeGenerationComboBoxItemsIndex);

                // [V29 2027-01] ADDED - WHERE THE PROMOTER OF AN OPERON IS PLACED. The table of operons gives, for each operon, the letter of the
                // genome at which the copying of it really begins. For 120 of the 209 operons that letter was never measured and the table simply
                // repeats the first letter of the operon itself, and a copy begun exactly there would carry no leader at all in front of the first
                // gene, so a ribosome would have nowhere to hold on to. These are the two ways of dealing with such an operon.
                const char *WayOfPlacingPromoterWhenThePlaceOfBeginningWasNeverMeasuredComboBoxItems[] = { "Place the promoter exactly where the table says, even when the beginning was never measured", "Move the promoter in front of the gene for those operons, so the copy carries a leader" };
                static int WayOfPlacingPromoterWhenThePlaceOfBeginningWasNeverMeasuredComboBoxItemsIndex = static_cast<int>(CellEngineConfigDataObject.WayOfPlacingPromoterWhenThePlaceOfBeginningWasNeverMeasured);
                ImGui::Combo(" Way Of Placing Promoter When The Place Of Beginning Was Never Measured", &WayOfPlacingPromoterWhenThePlaceOfBeginningWasNeverMeasuredComboBoxItemsIndex, WayOfPlacingPromoterWhenThePlaceOfBeginningWasNeverMeasuredComboBoxItems, IM_ARRAYSIZE(WayOfPlacingPromoterWhenThePlaceOfBeginningWasNeverMeasuredComboBoxItems));
                CellEngineConfigDataObject.WayOfPlacingPromoterWhenThePlaceOfBeginningWasNeverMeasured = static_cast<UnsignedInt>(WayOfPlacingPromoterWhenThePlaceOfBeginningWasNeverMeasuredComboBoxItemsIndex);

                // [V38 2027-01] THE TWO WAYS OF PUTTING THE NUCLEOTIDES OF THE CHROMOSOME INTO VOXELS, and the old one kept as the first choice.
                // The length of the axis below decides how far the chromosome reaches through the cell; the choice here decides whether the chain
                // has holes in it. They used to be the same number, which is why a chromosome that touched everywhere sat in a ball in the middle.
                const char *TypeOfPlacingNucleotidesInVoxelSpaceComboBoxItems[] = { "One voxel for each nucleotide - a nucleotide whose place does not touch its neighbour is dragged to one which does (the chromosome then shrinks towards the middle)", "Bridge with a second voxel only where the chain would break - nothing is dragged, so the chromosome reaches the wall and has no holes", "Always two voxels for each nucleotide - put the length of the axis at 2.0 and the chain is a solid line by construction" };
                static int TypeOfPlacingNucleotidesInVoxelSpaceComboBoxItemsIndex = static_cast<int>(CellEngineConfigDataObject.TypeOfPlacingNucleotidesInVoxelSpace);
                ImGui::Combo(" Way Of Placing The Nucleotides Of The Chromosome Into Voxels", &TypeOfPlacingNucleotidesInVoxelSpaceComboBoxItemsIndex, TypeOfPlacingNucleotidesInVoxelSpaceComboBoxItems, IM_ARRAYSIZE(TypeOfPlacingNucleotidesInVoxelSpaceComboBoxItems));
                CellEngineConfigDataObject.TypeOfPlacingNucleotidesInVoxelSpace = static_cast<CellEngineConfigData::TypesOfPlacingNucleotidesInVoxelSpace>(TypeOfPlacingNucleotidesInVoxelSpaceComboBoxItemsIndex);

                // [V39 2027-01] how the two voxels of one and the same nucleotide meet each other - by a whole wall, by an edge, or by a corner
                const char *TypeOfJoiningTheTwoVoxelsOfOneNucleotideComboBoxItems[] = { "As it comes out - the voxel nearest the neighbour is taken, which may share a wall, only an edge, or only a corner", "At least by an edge - a join by a corner alone can never happen", "At least by a wall - the nucleotide is always one solid block of two cubes", "A square of four voxels for the whole base pair - two voxels of the nucleotide joined by a wall, and the nucleotide paired with it alongside, also by a wall" };
                static int TypeOfJoiningTheTwoVoxelsOfOneNucleotideComboBoxItemsIndex = static_cast<int>(CellEngineConfigDataObject.TypeOfJoiningTheTwoVoxelsOfOneNucleotide);
                ImGui::Combo(" Way The Two Voxels Of One Nucleotide Are Joined", &TypeOfJoiningTheTwoVoxelsOfOneNucleotideComboBoxItemsIndex, TypeOfJoiningTheTwoVoxelsOfOneNucleotideComboBoxItems, IM_ARRAYSIZE(TypeOfJoiningTheTwoVoxelsOfOneNucleotideComboBoxItems));
                CellEngineConfigDataObject.TypeOfJoiningTheTwoVoxelsOfOneNucleotide = static_cast<CellEngineConfigData::TypesOfJoiningTheTwoVoxelsOfOneNucleotide>(TypeOfJoiningTheTwoVoxelsOfOneNucleotideComboBoxItemsIndex);

                // [V44 2027-01] belongs with the fourth way above: what to do when no square can be found which meets the square before it by a
                // wall or by an edge, and how far to look for a square of four free voxels at all
                ImGui::Checkbox(" Allow The Squares Of Two Base Pairs To Meet Only By A Corner", &CellEngineConfigDataObject.AllowTheSquaresOfTwoBasePairsToMeetOnlyByACorner);
                ImGui::InputScalar(" Greatest Distance In Voxels Searched For The Square Of A Base Pair", ImGuiDataType_U64, &CellEngineConfigDataObject.GreatestDistanceInVoxelsSearchedForTheSquareOfABasePair);

                // how far the axis of the chromosome advances for one base pair, in voxels - this alone decides how far the chromosome reaches.
                // 1.5 carries it to the wall of the cell; 2.0 belongs with "always two voxels"; 1.0 leaves it in a ball in the middle.
                ImGui::InputDouble(" Number Of Voxels Of Advance Of The Chromosome Per Base Pair", &CellEngineConfigDataObject.NumberOfVoxelsOfAdvanceOfChromosomePerBasePair, 0.1, 0.5, "%.2f");

                // and whether the place where the copying begins is used as the position of the promoter at all; when this is off, a promoter is
                // only recognised by the letters of its boxes, which finds 48 promoters of 98 genes instead of 190 promoters of 438 genes
                ImGui::Checkbox(" Use The Place Where Transcription Begins As The Position Of The Promoter", &CellEngineConfigDataObject.UseTranscriptionStartSiteAsPositionOfPromoter);

                // whether the reactions of transcription and translation, and those of the digestion of proteins, are added at all when the whole
                // cell is generated. With these switched off a run shows no transcription and no translation whatsoever.
                ImGui::Checkbox(" Add The Chemical Reactions Of Transcription And Translation", &CellEngineConfigDataObject.AddChemicalReactionsOfTranscriptionAndTranslation);
                ImGui::Checkbox(" Add The Chemical Reactions Of Digestion Of Proteins By Protease", &CellEngineConfigDataObject.AddChemicalReactionsOfDigestionOfProteinsByProtease);

                ImGui::TextUnformatted(AlignString("NUMBER OF LIPID PARTICLES THE CHOSEN MEMBRANE WILL PLACE: " + to_string(CellEngineRealRandomParticlesInVoxelSpaceGenerator::GetExpectedNumberOfParticlesOfMembraneBilayer(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension)), StringLength).c_str());

                // [PHASES 2026-12] ADDED - the whole cell generated phase by phase, in the order which the chromosome needs: the large
                // bodies first, then the chromosome around them, then everything which can be retried somewhere else. One phase per click
                // keeps the window drawing, and every phase writes where it has got to, here and in the log.
                // [V30 2027-01] ADDED - ONE BUTTON FOR EACH OF THE TEN PARTS OF THE GENERATION, STANDING HERE IN THE ORDER IN WHICH THE PARTS
                // MUST BE DONE, which is NOT the order in which the older single buttons stand further up in this menu.
                //
                // Why these were needed. Three pieces of the generation had no button of their own at all, so a cell put together by pressing the
                // older buttons one by one was missing them, and the person pressing had no way of knowing:
                //    the complexes which CROSS the membrane, which must go in BEFORE the lipid, because such a complex needs a clear line of
                //    voxels from the inner face to the outer one and the two leaflets of lipid lie exactly across that line;
                //    the complexes of the membrane in the peripheral layer, which carry the compartment m;
                //    the free nucleotides and the particles of protein being built, WITHOUT WHICH NEITHER TRANSCRIPTION NOR TRANSLATION CAN EVER
                //    BEGIN, because the reactions would have no free letters to build an RNA from and no particle to become the new protein.
                // Each button below runs its part through exactly the same code as the whole generation does, so the two can never drift apart,
                // and each writes down the same figures: what it added, of which kinds, and how long it took.
                //
                // The two orders inside the list are not free choices: the ribosomes and the polymerases go in BEFORE the chromosome, because they
                // are the obstacles the chromosome must fold around, and the channels go in before the lipid, as said above.
                // [V30 CORRECTED 2027-01] A TEXT LONGER THAN THE WIDTH MUST NEVER BE HANDED TO AlignString. That function pads a text out to the
                // width by making a second text of (width minus the length of the first), and both of those are whole numbers WITHOUT a sign. When
                // the text is LONGER than the width that subtraction does not become a negative number - it wraps round to an enormous one - and
                // asking for a text of that many spaces throws the error "basic_string::_M_create", which is caught by the one catch that wraps
                // this whole menu function, so the menu simply reports an error and nothing is drawn. The heading written here was 99 characters
                // against a width of 90, and that is what threw. It is shortened, and every text made here is now cut to the width before it is
                // handed over, so no wording written here later can ever throw again.
                ImGui::TextUnformatted(AlignString("GENERATE THE WHOLE CELL ONE PART AT A TIME:", StringLength).c_str());

                for (UnsignedInt IndexOfPhaseForButton = 0; IndexOfPhaseForButton < CellEngineWholeCellGenerationPhasesManager::GetNumberOfPhases(); IndexOfPhaseForButton++)
                {
                    const std::string NameOfTheButtonOfThisPart = "PART " + to_string(IndexOfPhaseForButton + 1) + " OF " + to_string(CellEngineWholeCellGenerationPhasesManager::GetNumberOfPhases()) + ": " + CellEngineWholeCellGenerationPhasesManager::GetNameOfPhase(IndexOfPhaseForButton);

                    if (ImGui::Button(AlignString(NameOfTheButtonOfThisPart, StringLength).c_str()) == true)
                        WholeCellGenerationPhasesManagerObject.ExecuteChosenPhaseOfGenerationOfWholeCell(IndexOfPhaseForButton);
                }

                ImGui::TextUnformatted(AlignString("OR ALL TEN PARTS TOGETHER - THE SAME WORK IN THE SAME ORDER:", StringLength).c_str());

                if (ImGui::Button(AlignString("GENERATE WHOLE CELL - START FROM FIRST PHASE (NEW)", StringLength).c_str()) == true)
                    WholeCellGenerationPhasesManagerObject.StartGenerationOfWholeCellFromFirstPhase();
                if (ImGui::Button(AlignString("GENERATE WHOLE CELL - EXECUTE NEXT PHASE (NEW)", StringLength).c_str()) == true)
                    WholeCellGenerationPhasesManagerObject.ExecuteNextPhaseOfGenerationOfWholeCell();
                if (ImGui::Button(AlignString("GENERATE WHOLE CELL - ALL PHASES AT ONCE (NEW)", StringLength).c_str()) == true)
                    WholeCellGenerationPhasesManagerObject.ExecuteAllPhasesOfGenerationOfWholeCell();

                ImGui::TextUnformatted(AlignString(WholeCellGenerationPhasesManagerObject.GetTextOfProgressOfGeneration(), StringLength).c_str());

                if (WholeCellGenerationPhasesManagerObject.AreAllPhasesExecuted() == false)
                    ImGui::TextUnformatted(AlignString("NEXT PHASE: " + CellEngineWholeCellGenerationPhasesManager::GetNameOfPhase(WholeCellGenerationPhasesManagerObject.GetIndexOfNextPhaseToExecute()), StringLength).c_str());

                for (const auto& ResultOfPhase : WholeCellGenerationPhasesManagerObject.GetResultsOfPhases())
                {
                    ImGui::TextUnformatted(AlignString("  " + ResultOfPhase.NameOfPhase + " - added " + to_string(ResultOfPhase.NumberOfParticlesAddedInPhase) + " particles in " + to_string(ResultOfPhase.TimeOfPhaseInSeconds) + " s", StringLength).c_str());

                    // [PER TYPE 2026-12] ADDED - which kinds of particle the phase placed, one line each, so the menu says what was generated
                    for (const auto& [NameOfTypeOfParticle, NumberOfParticlesOfType] : ResultOfPhase.NumbersOfParticlesAddedPerType)
                        ImGui::TextUnformatted(AlignString("        " + NameOfTypeOfParticle + " = " + to_string(NumberOfParticlesOfType), StringLength).c_str());
                }

                if (ImGui::Button(AlignString("GENERATE MEMBRANE BILAYER (NEW)", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateMembraneBilayerOfWholeCell();
                if (ImGui::Button(AlignString("GENERATE MEMBRANE PROTEINS IN PERIPHERAL LAYER (NEW)", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateMembraneProteinsInPeripheralLayer();
                if (ImGui::Button(AlignString("GENERATE EXTRACELLULAR PARTICLES OUTSIDE MEMBRANE (NEW)", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateExtracellularParticlesOutsideMembrane();
                if (ImGui::Button(AlignString("CLEAR ALL PARTICLES AND KEEP THE CHROMOSOME (NEW)", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->ClearAllParticlesExceptNucleicAcids();

                if (ImGui::Button(AlignString("GENERATE ALL RANDOM PARTICLES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->GenerateAllRealRandomParticles();

                const UnsignedInt Radius1 = CellEngineConfigDataObject.Radius1ForGenerationOfParticles;
                const UnsignedInt Radius1Size = CellEngineConfigDataObject.Radius1SizeForGenerationOfParticles;
                const UnsignedInt Radius2 = CellEngineConfigDataObject.Radius2ForGenerationOfParticles;
                const UnsignedInt Radius2Size = CellEngineConfigDataObject.Radius2SizeForGenerationOfParticles;

                if (ImGui::Button(AlignString("SHOW DATA PARAMETERS", StringLength).c_str()) == true)
                    LoggersManagerObject.Log(STREAM("R = " << Radius1 << " " << Radius1Size << " " << Radius2 << " " << Radius2Size));

                if (ImGui::Button(AlignString("GENERATE RANDOM RIBOSOMES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::Ribosome, false, Radius1, Radius1Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM RNA POLYMERASE", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::RNAPolymerase, false, Radius1, Radius1Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM DNA POLYMERASE", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::DNAPolymerase, false, Radius1, Radius1Size);

                if (ImGui::Button(AlignString("GENERATE RANDOM MEMBRANE PARTICLES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::MembraneProtein, false, Radius2, Radius2Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM RIBOSOMES PARTICLES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::RibosomeProtein, false, Radius1, Radius1Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM DNA POLYMERASE P PARTICLES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::PolymeraseProtein, false, Radius1, Radius1Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM RNA POLYMERASE P PARTICLES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::RNAPolymeraseProtein, false, Radius1, Radius1Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM PROTEIN FRAC PARTICLES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::ProteinFrac, false, Radius1, Radius1Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM OTHER PROTEIN PARTICLES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::OtherProtein, false, Radius1, Radius1Size);

                if (ImGui::Button(AlignString("GENERATE RANDOM tRNA PARTICLES_uncharged", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::tRNA_uncharged, false, Radius1, Radius1Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM tRNA PARTICLES_charged", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::tRNA_charged, false, Radius1, Radius1Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM mRNA PARTICLES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::mRNA, false, Radius1, Radius1Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM rRNA PARTICLES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::rRNA, false, Radius1, Radius1Size);

                if (ImGui::Button(AlignString("GENERATE RANDOM tRNA PARTICLES_uncharged M", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::tRNA_uncharged, true, Radius1, Radius1Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM tRNA PARTICLES_charged M", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::tRNA_charged, true, Radius1, Radius1Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM mRNA PARTICLES M", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::mRNA, true, Radius1, Radius1Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM rRNA PARTICLES M", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::rRNA, true, Radius1, Radius1Size);

                if (ImGui::Button(AlignString("GENERATE RANDOM BASIC PARTICLES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::Basic, false, Radius1, Radius1Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM LIPID PARTICLES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::Lipid, false, Radius2, Radius2Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM OTHER PARTICLES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::Other, false, Radius1, Radius1Size);

                if (ImGui::Button(AlignString("SHOW POLYMERASE PARTICLES TYPES DATA", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->ShowParticlesKindsData(ParticlesTypes::RNAPolymerase);
            }
        }
        CATCH("modification of often operations voxel simulation space parameters menu")
    }

    static void SavingAndReadingParticlesFromDataFileVoxelSimulationSpaceParametersMenu(const UnsignedInt StringLength)
    {
        try
        {
            if (ImGui::CollapsingHeader("SAVING AND READING PARTICLES TO AND FROM FILE", ImGuiTreeNodeFlags_DefaultOpen))
            {
                if (ImGui::Button(AlignString("SAVE PARTICLES DATA TO BINARY FILE", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->SaveDataToFile();
                if (ImGui::Button(AlignString("READ PARTICLES DATA FROM BINARY FILE", StringLength).c_str()) == true)
                {
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->ClearWholeVoxelSpace();
                    CellEngineDataFileObjectPointer->ReadDataFromFile(false, false, CellEngineConfigData::TypesOfFileToRead::BinaryFile);
                }
            }
        }
        CATCH("modification of saving and reading particles from data file operations voxel simulation space parameters menu")
    }

    static void StatisticsVoxelSimulationSpaceParametersMenu(const UnsignedInt StringLength)
    {
        try
        {
            if (ImGui::CollapsingHeader("STATISTICS OF SIMULATION", ImGuiTreeNodeFlags_DefaultOpen))
            {
                if (ImGui::Button(AlignString("ZERO STATISTICS CONTAINERS", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->SetMakeSimulationStepNumberZero();
                if (ImGui::Button(AlignString("INCREMENT STATISTICS LEVEL", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->SetIncSimulationStepNumber();
                if (ImGui::Button(AlignString("SAVE PARTICLES STATISTICS", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->SaveParticlesStatisticsOnce();
                if (ImGui::Button(AlignString("JOIN REACTIONS STATISTICS FROM THREADS", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->JoinReactionsStatisticsFromThreads(CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->SavedReactionsMap, CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->SimulationStepNumber);
                if (ImGui::Button(AlignString("SAVE REACTIONS STATISTICS TO FILE", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->SaveReactionsStatisticsToFile();
                if (ImGui::Button(AlignString("SAVE HISTOGRAM OF PARTICLES TO FILE", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->SaveHistogramOfParticlesStatisticsToFile();
                if (ImGui::Button(AlignString("SAVE NUMBER OF PARTICLES TO FILE", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer->SaveNumberOfParticlesStatisticsToFile();
            }
        }
        CATCH("modification of statistics operations voxel simulation space parameters menu")
    }

    static void CombinatoricsMenu()
    {
        try
        {
            if (ImGui::CollapsingHeader("COMBINATORICS", ImGuiTreeNodeFlags_DefaultOpen))
            {
                if (ImGui::Button("DEMONSTRATION") == true)
                    ShowDemoTest();
            }
        }
        CATCH("modification of combinatorics operations voxel simulation space parameters menu")
    }

    static void VoxelSimulationSpaceVisibility(const ImGuiWindowFlags WindowFlags, const bool ModifiableWindow)
    {
        try
        {
            if (CellEngineDataFileObjectPointer->CellEngineVoxelSimulationSpaceObjectPointer != nullptr)
            {
                const auto CellEngineOpenGLVoxelSimulationSpaceVisualiserObjectPointer = dynamic_cast<CellEngineOpenGLVisualiserOfVoxelSimulationSpace*>(CellEngineOpenGLVisualiserPointer.get());

                const auto StartPos = CellEngineOpenGLVoxelSimulationSpaceVisualiserObjectPointer->GetStartPositions();
                static int DrawSpaceStartXYZ[3] = { static_cast<int>(get<0>(StartPos)), static_cast<int>(get<1>(StartPos)), static_cast<int>(get<2>(StartPos)) };
                ImGui::DragInt3("StartX StartY StartZ", DrawSpaceStartXYZ, 1, 0, static_cast<int>(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension), "%d", ImGuiSliderFlags_AlwaysClamp);

                const auto Steps = CellEngineOpenGLVoxelSimulationSpaceVisualiserObjectPointer->GetSteps();
                static int DrawSpaceStepsXYZ[3] = { static_cast<int>(get<0>(Steps)), static_cast<int>(get<1>(Steps)), static_cast<int>(get<2>(Steps)) };
                ImGui::DragInt3("StepX  StepY  StepZ", DrawSpaceStepsXYZ, 1, 0, static_cast<int>(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension), "%d", ImGuiSliderFlags_AlwaysClamp);

                const auto Sizes = CellEngineOpenGLVoxelSimulationSpaceVisualiserObjectPointer->GetSizes();
                static int DrawSpaceSizesXYZ[3] = { static_cast<int>(get<0>(Sizes)), static_cast<int>(get<1>(Sizes)), static_cast<int>(get<2>(Sizes)) };
                ImGui::DragInt3("SizeX  SizeY  SizeZ", DrawSpaceSizesXYZ, 1, 0, static_cast<int>(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension), "%d", ImGuiSliderFlags_AlwaysClamp);

                constexpr UnsignedInt StringLength = 70;


                VoxelSimulationSpaceParametersMenu(CellEngineOpenGLVoxelSimulationSpaceVisualiserObjectPointer, DrawSpaceStartXYZ, DrawSpaceStepsXYZ, DrawSpaceSizesXYZ, StringLength);

                OftenOperationsVoxelSimulationSpaceParametersMenu(DrawSpaceStartXYZ, DrawSpaceStepsXYZ, DrawSpaceSizesXYZ, StringLength);

                DiffusionVoxelSimulationSpaceParametersMenu(DrawSpaceStartXYZ, DrawSpaceStepsXYZ, DrawSpaceSizesXYZ, StringLength);

                ReactionsVoxelSimulationSpaceParametersMenu(DrawSpaceStartXYZ, DrawSpaceStepsXYZ, DrawSpaceSizesXYZ, StringLength, WindowFlags, ModifiableWindow);

                SimulationsVoxelSimulationSpaceParametersMenu(StringLength);

                DNARandomGeneratorVoxelSimulationSpaceParametersMenu(StringLength);

                RandomParticlesGeneratorVoxelSimulationSpaceParametersMenu(StringLength);

                SavingAndReadingParticlesFromDataFileVoxelSimulationSpaceParametersMenu(StringLength);

                StatisticsVoxelSimulationSpaceParametersMenu(StringLength);

                CombinatoricsMenu();
            }
        }
        CATCH("executing voxel simulation space visibility menu")
    }

    static void DiffusionFullAtomSimulationSpaceParametersMenu(const UnsignedInt StringLength)
    {
        try
        {
            int IDButton = 1;
            float Nothing;

            if (ImGui::CollapsingHeader("WORK", ImGuiTreeNodeFlags_DefaultOpen))
            {
                ColorButton(AlignString("START WORK", StringLength).c_str(), Nothing, 0, 0, 0, 3, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue){});
                ColorButton(AlignString("STOP WORK", StringLength).c_str(), Nothing, 0, 0, 0, 0, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue){});
            }

            if (ImGui::CollapsingHeader("DIFFUSION", ImGuiTreeNodeFlags_DefaultOpen))
            {
                ColorButton(AlignString("START DIFFUSION", StringLength).c_str(), Nothing, 0, 0, 0, 3, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue){});
                ColorButton(AlignString("STOP DIFFUSION", StringLength).c_str(), Nothing, 0, 0, 0, 0, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue){});

                constexpr UnsignedInt AdditionalSpaceBoundFactor = 20;
                constexpr double MultiplyElectricChargeFactor = 100;

                ColorButton(AlignString("MAKE ONE STEP OF DIFFUSION IN BOUNDS FOR WHOLE CELL SPACE", StringLength).c_str(), Nothing, 0, 0, 0, 3, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateNStepsOfDiffusionForWholeCellSpace(nullptr, true, UnusedValueRealType, UnusedValueRealType, UnusedValueRealType, UnusedValueRealType, UnusedValueRealType, UnusedValueRealType, UnusedValueRealType, UnusedValueRealType, UnusedValueRealType, CellEngineConfigDataObject.NumberOfStepsInSimulationOutside);
                });
            }
        }
        CATCH("modification of diffusion operations atom simulation space parameters menu")
    }

    static void MenuFullAtomChemicalReactions(ImGuiWindowFlags WindowFlags, const bool& ModifiableWindow, const int DrawSpaceStartXYZ[], const int DrawSpaceSizesXYZ[], bool* OpenMenuChemicalReactionsWindow)
    {
        try
        {
            constexpr UnsignedInt StringLength = 90;
            constexpr UnsignedInt PrefixStringLength = 0;

            if (ModifiableWindow == false)
                ImGui::Begin("Chemical ChemicalReactions Menu", nullptr, WindowFlags);
            else
                ImGui::Begin("Chemical ChemicalReactions Menu");

            ImGui::Text("CHOOSE REACTION");

            #ifdef DNA_RNA_CHOSEN_REACTIONS_TEST
            if (ImGui::Button(AlignString("ONLY FIND PARTICLES NR = 0", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(0, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);

            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-STD ONLY WITH SEQ NR = 1101", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(1101, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);

            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-CUT 1 SEQ NR = 10", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(10, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);
            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-CUT 2 SEQ SHIFT 3 10 NR = 40", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(40, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);
            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-CUT 2 SEQ SHIFT 7 3 NR = 41", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(41, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);
            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-CUT 2 SEQ SHIFT 3 10 NR = 42", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(42, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);

            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-LINK 1 SEQ NR = 20", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(20, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);
            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-LINK 1 ANY NR = 30", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(30, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);
            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-LINK 2 ANY EQU SAME NR = 80", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(80, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);

            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-LINK 2 SEQ COMPLEMENT NR = 60", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(60, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);
            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-LINK 2 SEQ COMPLEMENT NR = 61", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(61, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);
            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-LINK 2 ANY COMPLEMENT NR = 70", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(70, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);

            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-CUT CRISPER 1 NR = 100", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(100, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);
            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-CUT CRISPER 2 NR = 110", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(110, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);

            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-POLYMERASE DNA START SEQ SPACE NR = 150", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(150, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);
            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-POLYMERASE DNA CONTINUE SPACE NR = 160", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(160, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);

            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-RIBOSOME RNA START SEQ SPACE NR = 170", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(170, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);
            if (ImGui::Button(AlignString("DO CHOSEN REACTION IN SELECTED SPACE-RIBOSOME RNA CONTINUE SPACE NR = 180", StringLength, PrefixStringLength).c_str()) == true)
                CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateOneChosenReactionForSelectedSpace(180, DrawSpaceStartXYZ[0], DrawSpaceStartXYZ[1], DrawSpaceStartXYZ[2], DrawSpaceSizesXYZ[0], DrawSpaceSizesXYZ[1], DrawSpaceSizesXYZ[2]);
            #endif

            if (ImGui::Button(AlignString("CLOSE", StringLength, PrefixStringLength).c_str()) == true)
                *OpenMenuChemicalReactionsWindow = false;

            ImGui::End();
        }
        CATCH("executing menu full atom chemical reactions");
    }

    static void ReactionsFullAtomSimulationSpaceParametersMenu(const UnsignedInt StringLength, const ImGuiWindowFlags WindowFlags, const bool ModifiableWindow, const int DrawSpaceStartXYZ[], const int DrawSpaceSizesXYZ[])
    {
        try
        {
            if (ImGui::CollapsingHeader("REACTIONS", ImGuiTreeNodeFlags_DefaultOpen))
            {
                int IDButton = 1;
                float Nothing;

                ColorButton(AlignString("MAKE ONE STEP OF RANDOM REACTIONS FOR WHOLE CELL SPACE", StringLength).c_str(), Nothing, 0, 0, 0, 6, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateNStepsOfOneRandomReactionForWholeCellSpace(0, 0, 0, 32, 32, 32, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.NumberOfStepsInSimulationOutside);
                });

                ImGui::Text("");

                if (ImGui::Button(AlignString("PRINT CHEMICAL REACTIONS", StringLength).c_str()) == true)
                    ChemicalReactionsManagerObject.PrintChemicalReactions();

                static bool OpenMenuChemicalReactionsWindow = false;
                if (ImGui::Button(AlignString("CHOOSE CHEMICAL REACTION", StringLength).c_str()) == true)
                    OpenMenuChemicalReactionsWindow = true;

                if (OpenMenuChemicalReactionsWindow == true)
                    MenuFullAtomChemicalReactions(WindowFlags, ModifiableWindow, DrawSpaceStartXYZ, DrawSpaceSizesXYZ, &OpenMenuChemicalReactionsWindow);
            }
        }
        CATCH("modification of reactions operations full atom simulation space parameters menu")
    }
    #endif

    static void MakeNStepsOfSimulationWithoutParallelExecution()
    {
        const UnsignedInt NumberOfAllParticlesBeforeSimulation = CellEngineDataFileObjectPointer->GetNumberOfAllParticles();

        LoggersManagerObject.Log(STREAM(""));
        LoggersManagerObject.Log(STREAM(""));

         CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SetZeroForAllParallelExecutionVariables();

        LoggersManagerObject.Log(STREAM("NUMBER OF ALL PARTICLES BEFORE SIMULATION = " << NumberOfAllParticlesBeforeSimulation));
        LoggersManagerObject.Log(STREAM("START NOT PARALLEL SIMULATION"));
        LoggersManagerObject.Log(STREAM(""));

        CellEngineConfigDataObject.NonParallelProcessesExecution = true;

        const auto start_time = chrono::high_resolution_clock::now();

        if (CellEngineUseful::IsIn(CellEngineConfigDataObject.TypeOfSimulation, { CellEngineConfigData::TypesOfSimulation::BothReactionsAndDiffusion, CellEngineConfigData::TypesOfSimulation::OnlyReactions }))
            CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateNStepsOfOneRandomReactionForWholeCellSpace(0, 0, 0, 32, 32, 32, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension, CellEngineConfigDataObject.NumberOfStepsInSimulationOutside);
        if (CellEngineUseful::IsIn(CellEngineConfigDataObject.TypeOfSimulation, { CellEngineConfigData::TypesOfSimulation::BothReactionsAndDiffusion, CellEngineConfigData::TypesOfSimulation::OnlyDiffusion }))
            CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateNStepsOfDiffusionForWholeCellSpace(nullptr, true, UnusedValueRealType, UnusedValueRealType, UnusedValueRealType, UnusedValueRealType, UnusedValueRealType, UnusedValueRealType, UnusedValueRealType, UnusedValueRealType, UnusedValueRealType, CellEngineConfigDataObject.NumberOfStepsInSimulationOutside);

        const auto stop_time = chrono::high_resolution_clock::now();

        CellEngineConfigDataObject.NonParallelProcessesExecution = false;

        const UnsignedInt NumberOfAllParticlesAfterSimulation = CellEngineDataFileObjectPointer->GetNumberOfAllParticles();

        LoggersManagerObject.Log(STREAM(""));
        LoggersManagerObject.Log(STREAM("END NOT PARALLEL SIMULATION"));
        LoggersManagerObject.Log(STREAM("NUMBER OF ALL PARTICLES AFTER SIMULATION = " << NumberOfAllParticlesAfterSimulation));
        LoggersManagerObject.Log(STREAM("DIFFERENCE OF ALL PARTICLES BEFORE AND AFTER SIMULATION = " << NumberOfAllParticlesAfterSimulation - NumberOfAllParticlesBeforeSimulation));
        LoggersManagerObject.Log(STREAM(""));

        CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GatherAllParallelExecutionVariables();

        LoggersManagerObject.Log(STREAM(""));
        LoggersManagerObject.Log(STREAM(GetDurationTimeInOneLineStr(start_time, stop_time, "Execution of generating one step simulation in whole cell space has taken time: ","Execution in threads")));
    }

    static void MakeSimulationInSingleThreadWithSavingGeneratedRandomValues()
    {
        CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->ClearSavedGeneratedRandomValuesVector();

        CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SetGeneratingRandomValuesParameters(true, false);

        MakeNStepsOfSimulationWithoutParallelExecution();

        CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SetGeneratingRandomValuesParameters(false, false);

        LoggersManagerObject.Log(STREAM("SAVED IN MEM GENERATED RANDOM VALUES VECTOR SIZE = " << CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SavedGeneratedRandomValuesVector.size() << " " << CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SavedGeneratedRandomValuesVector[0].Type));
    }

    static void RemakeSimulationInSingleThreadWhileGettingSavedRandomValues()
    {
        LoggersManagerObject.Log(STREAM("REDO SIM FROM SAVED GENERATED RANDOM VALUES VECTOR SIZE = " << CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SavedGeneratedRandomValuesVector.size() << " " << CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SavedGeneratedRandomValuesVector[0].Type));

        CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GetRandomValueIndex = 0;

        CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SetGeneratingRandomValuesParameters(false, true);

        MakeNStepsOfSimulationWithoutParallelExecution();

        CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SetGeneratingRandomValuesParameters(false, false);
    }

    #ifdef USE_OPENGL
    static void SimulationsFullAtomSimulationSpaceParametersMenu(const UnsignedInt StringLength)
    {
        try
        {
            if (ImGui::CollapsingHeader("SIMULATIONS FULL ATOM", ImGuiTreeNodeFlags_DefaultOpen))
            {
                int IDButton = 1;
                float Nothing;

                if (CellEngineConfigDataObject.FullAtomMPIParallelProcessesExecution == true && MPIProcessDataObject.CurrentMPIProcessIndex == CellEngineConfigDataObject.MainMPIProcessNumber)
                {
                    const char *MPIProcessesSynchronizationComboBoxItems[] = { "1 Symmetrical", "2 Not Symmetrical" };
                    static int MPIProcessesSynchronizationComboBoxItemsIndex = static_cast<int>(CellEngineConfigDataObject.TypeOfSychronizationfSimulationExecutedInMPIProcesses) - 1;
                    ImGui::Combo(" MPI Processes Synchronization Type", &MPIProcessesSynchronizationComboBoxItemsIndex, MPIProcessesSynchronizationComboBoxItems, IM_ARRAYSIZE(MPIProcessesSynchronizationComboBoxItems));
                    CellEngineConfigDataObject.TypeOfSychronizationfSimulationExecutedInMPIProcesses = static_cast<CellEngineConfigData::TypesOfSychronizationfSimulationExecutedInMPIProcesses>(MPIProcessesSynchronizationComboBoxItemsIndex + 1);
                }
                else
                {
                    const char *ThreadsSynchronizationComboBoxItems[] = { "1 Global Barrier", "2 Local Barriers", "3 Conditional Variable Two Mutexes", "4 Conditional Variable One Mutex" };
                    static int ThreadsSynchronizationComboBoxItemsIndex = static_cast<int>(CellEngineConfigDataObject.TypeOfSychronizationfSimulationExecutedInThreads) - 1;
                    ImGui::Combo(" Threads Synchronization Type", &ThreadsSynchronizationComboBoxItemsIndex, ThreadsSynchronizationComboBoxItems, IM_ARRAYSIZE(ThreadsSynchronizationComboBoxItems));
                    CellEngineConfigDataObject.TypeOfSychronizationfSimulationExecutedInThreads = static_cast<CellEngineConfigData::TypesOfSychronizationfSimulationExecutedInThreads>(ThreadsSynchronizationComboBoxItemsIndex + 1);
                }

                ImGui::Text("");
                ImGui::Text("Number Of Simulation Steps Outside");
                ImGui::DragInt("Num Of Steps Outside", &CellEngineConfigDataObject.NumberOfStepsInSimulationOutside, 1, 1, 1000, "%d", ImGuiSliderFlags_AlwaysClamp);

                ImGui::Text("");
                ImGui::Text("Number Of Simulation Steps Inside");
                ImGui::DragInt("Num Of Steps Inside", &CellEngineConfigDataObject.NumberOfStepsInSimulationInside, 1, 1, 1000, "%d", ImGuiSliderFlags_AlwaysClamp);

                ImGui::Text("");
                ImGui::Text("Type Of Simulation");
                int TypeOfSimulation = static_cast<int>(CellEngineConfigDataObject.TypeOfSimulation);
                ImGui::RadioButton("BothReactionsAndDiffusion", &TypeOfSimulation, 1);
                ImGui::RadioButton("Only Reactions ", &TypeOfSimulation, 2);
                ImGui::RadioButton("Only Diffusion", &TypeOfSimulation, 3);
                CellEngineConfigDataObject.TypeOfSimulation = static_cast<CellEngineConfigData::TypesOfSimulation>(TypeOfSimulation);
                ImGui::Text("");

                if (CellEngineConfigDataObject.FullAtomMPIParallelProcessesExecution == false)
                    ColorButton(AlignString("MAKE N STEPS OF SIMULATION FOR WHOLE CELL SPACE IN THREADS", StringLength).c_str(), Nothing, 0, 0, 0, 6, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
                    {
                        CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateNStepsOfSimulationForWholeCellSpaceInThreads(CellEngineConfigDataObject.NumberOfStepsInSimulationOutside, CellEngineConfigDataObject.NumberOfStepsInSimulationInside);
                    });

                if (CellEngineConfigDataObject.FullAtomMPIParallelProcessesExecution == true)
                    ColorButton(AlignString("MAKE N STEPS OF SIMULATION FOR WHOLE CELL SPACE IN MPI", StringLength).c_str(), Nothing, 0, 0, 0, 6, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
                    {
                        CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateNStepsOfSimulationForWholeCellSpaceInMPIProcess(CellEngineConfigDataObject.NumberOfStepsInSimulationOutside, CellEngineConfigDataObject.NumberOfStepsInSimulationInside);
                    });

                ColorButton(AlignString("MAKE N STEPS OF SIMULATION FOR WHOLE CELL SPACE NOT PARALLEL", StringLength).c_str(), Nothing, 0, 0, 0, 6, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    MakeNStepsOfSimulationWithoutParallelExecution();
                });

                ColorButton(AlignString("GATHER IMPORTANT DATA FROM THREADS AFTER SIMULATION", StringLength).c_str(), Nothing, 0, 0, 0, 6, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GatherCancelledParticlesIndexesFromThreads();
                });

                ColorButton(AlignString("CHECK PARTICLES CENTERS", StringLength).c_str(), Nothing, 0, 0, 0, 6, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
                {
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->CheckParticlesCenters(false);
                });

                if (ImGui::Button(AlignString("MAKE N STEPS OF RANDOM SIM FOR WHOLE CELL SPACE NOT PARALLEL AND SAVE", StringLength).c_str()) == true)
                    MakeSimulationInSingleThreadWithSavingGeneratedRandomValues();

                if (ImGui::Button(AlignString("MAKE SIMULATION FROM EARLIER SAVED GENERATED RANDOM VALUES", StringLength).c_str()) == true)
                    RemakeSimulationInSingleThreadWhileGettingSavedRandomValues();

                if (ImGui::Button(AlignString("SAVE GENERATED RANDOM VALUES TO FILE", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->WriteSavedGeneratedRandomValuesVectorToFile();

                if (ImGui::Button(AlignString("READ SAVED GENERATED RANDOM VALUES FROM FILE", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->ReadSavedGeneratedRandomValuesVectorFromFile();

                if (CellEngineConfigDataObject.FullAtomMPIParallelProcessesExecution == true)
                {
                    ColorButton(AlignString("CLOSE SIMULATION PROGRAM ALL PROCESSES IN MPI", StringLength).c_str(), Nothing, 0, 0, 0, 6, IDButton, [](float &VariableToChange, const float Step, const float MinValue, const float MaxValue)
                    {
                        glfwSetWindowShouldClose(ImGuiMenuWindow, GLFW_TRUE);
                    });
                }
            }
        }
        CATCH("modification of simulations operations full atom simulation space parameters menu")
    }

    static void RandomParticlesGeneratorFullAtomSimulationSpaceParametersMenu(const UnsignedInt StringLength)
    {
        try
        {
            if (ImGui::CollapsingHeader("RANDOM PARTICLES GENERATOR"))
            {
                if (ImGui::Button(AlignString("SHOW ALL PARTICLES KINDS", StringLength).c_str()) == true)
                    ParticlesKindsManagerObject.PrintAllParticleKinds();
                if (ImGui::Button(AlignString("SHOW NUMBER OF PARTICLES TYPES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->PrintNumberOfParticlesForAllMainTypesOfParticles();
                if (ImGui::Button(AlignString("UPDATE SEQUENCE", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->UpdateSequence(ParticlesTypes::mRNA);

                if (ImGui::Button(AlignString("CLEAR FULL ATOM SPACE AND PARTICLES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->ClearFullAtomSpaceAndParticles();
                if (ImGui::Button(AlignString("CLEAR DNA PARTICLES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->EraseAllDNAParticles();

                if (ImGui::Button(AlignString("GENERATE ALL RANDOM PARTICLES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateAllRealRandomParticles();

                const UnsignedInt Radius1 = CellEngineConfigDataObject.Radius1ForGenerationOfParticles;
                const UnsignedInt Radius1Size = CellEngineConfigDataObject.Radius1SizeForGenerationOfParticles;
                const UnsignedInt Radius2 = CellEngineConfigDataObject.Radius2ForGenerationOfParticles;
                const UnsignedInt Radius2Size = CellEngineConfigDataObject.Radius2SizeForGenerationOfParticles;

                if (ImGui::Button(AlignString("SHOW DATA PARAMETERS", StringLength).c_str()) == true)
                    LoggersManagerObject.Log(STREAM("R = " << Radius1 << " " << Radius1Size << " " << Radius2 << " " << Radius2Size));

                if (ImGui::Button(AlignString("GENERATE RANDOM RIBOSOMES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::Ribosome, false, Radius1, Radius1Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM RNA POLYMERASE", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::RNAPolymerase, false, Radius1, Radius1Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM DNA POLYMERASE", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::DNAPolymerase, false, Radius1, Radius1Size);

                if (ImGui::Button(AlignString("GENERATE RANDOM MEMBRANE PARTICLES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::MembraneProtein, false, Radius2, Radius2Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM RIBOSOMES PARTICLES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::RibosomeProtein, false, Radius1, Radius1Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM DNA POLYMERASE P PARTICLES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::PolymeraseProtein, false, Radius1, Radius1Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM RNA POLYMERASE P PARTICLES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::RNAPolymeraseProtein, false, Radius1, Radius1Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM PROTEIN FRAC PARTICLES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::ProteinFrac, false, Radius1, Radius1Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM OTHER PROTEIN PARTICLES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::OtherProtein, false, Radius1, Radius1Size);

                if (ImGui::Button(AlignString("GENERATE RANDOM tRNA PARTICLES_uncharged", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::tRNA_uncharged, false, Radius1, Radius1Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM tRNA PARTICLES_charged", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::tRNA_charged, false, Radius1, Radius1Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM mRNA PARTICLES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::mRNA, false, Radius1, Radius1Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM rRNA PARTICLES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::rRNA, false, Radius1, Radius1Size);

                if (ImGui::Button(AlignString("GENERATE RANDOM tRNA PARTICLES_uncharged M", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::tRNA_uncharged, true, Radius1, Radius1Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM tRNA PARTICLES_charged M", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::tRNA_charged, true, Radius1, Radius1Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM mRNA PARTICLES M", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::mRNA, true, Radius1, Radius1Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM rRNA PARTICLES M", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::rRNA, true, Radius1, Radius1Size);

                if (ImGui::Button(AlignString("GENERATE RANDOM BASIC PARTICLES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::Basic, false, Radius1, Radius1Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM LIPID PARTICLES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::Lipid, false, Radius2, Radius2Size);
                if (ImGui::Button(AlignString("GENERATE RANDOM OTHER PARTICLES", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->InsertNewRandomParticlesForType(ParticlesTypes::Other, false, Radius1, Radius1Size);

                if (ImGui::Button(AlignString("SHOW POLYMERASE PARTICLES TYPES DATA", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->ShowParticlesKindsData(ParticlesTypes::RNAPolymerase);
            }
        }
        CATCH("modification of often operations full atom simulation space parameters menu")
    }

    static void SavingAndReadingParticlesFromDataFileFullAtomSimulationSpaceParametersMenu(const UnsignedInt StringLength)
    {
        try
        {
            if (ImGui::CollapsingHeader("SAVING AND READING PARTICLES TO AND FROM FILE", ImGuiTreeNodeFlags_DefaultOpen))
            {
                if (ImGui::Button(AlignString("SAVE PARTICLES DATA TO BINARY FILE", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->SaveDataToFile();
                if (ImGui::Button(AlignString("READ PARTICLES DATA FROM BINARY FILE", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->ReadDataFromFile(false, false, CellEngineConfigData::TypesOfFileToRead::BinaryFile);
            }
        }
        CATCH("modification of saving and reading particles from data file operation full atom simulation space parameters menu")
    }

    static void StatisticsFullAtomSimulationSpaceParametersMenu(const UnsignedInt StringLength)
    {
        try
        {
            if (ImGui::CollapsingHeader("STATISTICS OF SIMULATION", ImGuiTreeNodeFlags_DefaultOpen))
            {
                if (ImGui::Button(AlignString("ZERO STATISTICS CONTAINERS", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SetMakeSimulationStepNumberZero();
                if (ImGui::Button(AlignString("INCREMENT STATISTICS LEVEL", StringLength).c_str()) == true)
                {
                    if (CellEngineConfigDataObject.FullAtomMPIParallelProcessesExecution == true)
                    {
                        int ValueToGet = 4;
                        MPI_Bcast(&ValueToGet, 1, MPI_INT, CellEngineConfigDataObject.MainMPIProcessNumber, MPI_COMM_WORLD);
                    }
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SetIncSimulationStepNumber();
                }
                if (ImGui::Button(AlignString("SAVE PARTICLES STATISTICS", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SaveParticlesStatisticsOnce();
                if (ImGui::Button(AlignString("JOIN REACTIONS STATISTICS FROM THREADS", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->JoinReactionsStatisticsFromThreads(CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SavedReactionsMap, CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SimulationStepNumber);
                if (ImGui::Button(AlignString("SAVE REACTIONS STATISTICS TO FILE", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SaveReactionsStatisticsToFile();
                if (ImGui::Button(AlignString("SAVE HISTOGRAM OF PARTICLES TO FILE", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SaveHistogramOfParticlesStatisticsToFile();

                if (ImGui::Button(AlignString("SAVE NUMBER OF PARTICLES TO FILE", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SaveNumberOfParticlesStatisticsToFile();

                if (ImGui::Button(AlignString("SAVE NUMBER OF PARTICLES IN SECTORS TO FILE", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->WriteNumberOfParticlesInEachSectorToFile();

                if (ImGui::Button(AlignString("SAVE NUMBER OF PARTICLES KINDS WITHOUT ATOMS", StringLength).c_str()) == true)
                    CellEngineFullAtomSimulationSpace::WriteNumberOfParticlesKindsWithoutAtoms();

                if (ImGui::Button(AlignString("SAVE TOTAL NUMBER OF PARTICLES TO FILE", StringLength).c_str()) == true)
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->WriteNumberOfParticlesToFile(false);
            }
        }
        CATCH("modification of statistics operations full atom simulation space parameters menu")
    }

    static void FullAtomSimulationSpaceVisibility(const ImGuiWindowFlags WindowFlags, const bool ModifiableWindow)
    {
        try
        {
            if (CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer != nullptr)
            {
                const auto CellEngineOpenGLFullAtomSimulationSpaceVisualiserObjectPointer = dynamic_cast<CellEngineOpenGLVisualiserOfFullAtomSimulationSpace*>(CellEngineOpenGLVisualiserPointer.get());

                const auto StartPos = CellEngineOpenGLFullAtomSimulationSpaceVisualiserObjectPointer->GetStartPositions();
                static int DrawSpaceStartXYZ[3] = { static_cast<int>(get<0>(StartPos)), static_cast<int>(get<1>(StartPos)), static_cast<int>(get<2>(StartPos)) };
                ImGui::DragInt3("StartX StartY StartZ", DrawSpaceStartXYZ, 1, 0, static_cast<int>(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension), "%d", ImGuiSliderFlags_AlwaysClamp);

                const auto Sizes = CellEngineOpenGLFullAtomSimulationSpaceVisualiserObjectPointer->GetSizes();
                static int DrawSpaceSizesXYZ[3] = { static_cast<int>(get<0>(Sizes)), static_cast<int>(get<1>(Sizes)), static_cast<int>(get<2>(Sizes)) };
                ImGui::DragInt3("SizeX  SizeY  SizeZ", DrawSpaceSizesXYZ, 1, 0, static_cast<int>(CellEngineConfigDataObject.SizeOfSimulationSpaceInEachDimension), "%d", ImGuiSliderFlags_AlwaysClamp);

                constexpr UnsignedInt StringLength = 70;

                DiffusionFullAtomSimulationSpaceParametersMenu(StringLength);

                ReactionsFullAtomSimulationSpaceParametersMenu(StringLength, WindowFlags, ModifiableWindow, DrawSpaceStartXYZ, DrawSpaceSizesXYZ);

                SimulationsFullAtomSimulationSpaceParametersMenu(StringLength);

                DNARandomGeneratorVoxelSimulationSpaceParametersMenu(StringLength);

                RandomParticlesGeneratorFullAtomSimulationSpaceParametersMenu(StringLength);

                SavingAndReadingParticlesFromDataFileFullAtomSimulationSpaceParametersMenu(StringLength);

                StatisticsFullAtomSimulationSpaceParametersMenu(StringLength);
            }
        }
        CATCH("executing full atom simulation space visibility menu")
    }

    static void VisibilityParametersOfParticles()
    {
        try
        {
            DensityOfDrawnAtomsMenu();

            DetailedVisibilityParametersOfParticles();

            TypesOfVisibilityMenu();

            AtomKindsMenu();

            TypeOfGeneratedColorsMenu();

            ChangeNumberOfParticlesMenu();
        }
        CATCH("drawing visibility parameters of particles")
    }

    static void MenuWindow2(const ImGuiWindowFlags WindowFlags, const bool ModifiableWindow)
    {
        try
        {
            if (ModifiableWindow == false)
                ImGui::Begin("Details Of Cell Drawing", nullptr, WindowFlags);
            else
                ImGui::Begin("Details Of Cell Drawing");

            if (ImGui::CollapsingHeader("Visibility parameters of particles", ImGuiTreeNodeFlags_DefaultOpen))
                VisibilityParametersOfParticles();

            if (CellEngineConfigDataObject.TypeOfSpace == CellEngineConfigData::TypesOfSpace::VoxelSimulationSpace)
                if (ImGui::CollapsingHeader("Visibility of Voxel Simulation Space", ImGuiTreeNodeFlags_DefaultOpen))
                    VoxelSimulationSpaceVisibility(WindowFlags, ModifiableWindow);

            if (CellEngineConfigDataObject.TypeOfSpace == CellEngineConfigData::TypesOfSpace::FullAtomSimulationSpace)
                if (ImGui::CollapsingHeader("Visibility of Voxel Simulation Space", ImGuiTreeNodeFlags_DefaultOpen))
                    FullAtomSimulationSpaceVisibility(WindowFlags, ModifiableWindow);

            ImGui::End();
        }
        CATCH("executing menu window 2");
    }

    static void glfw_error_callback(int Error, const char *Description)
    {
        LoggersManagerObject.Log(STREAM("Glfw Error nr " << Error << " : " << Description << endl));
    }

    GLFWwindow *PrepareImGuiMenuGLFWData()
    {
        try
        {
            glfwSetErrorCallback(glfw_error_callback);
            if (!glfwInit())
            #ifdef WINDOWS_PLATFORM
                ExitProcess(1);
            #endif
            #ifdef UNIX_PLATFORM
                exit(1);
            #endif

            Info.WindowWidth = 1600;
            Info.WindowHeight = 1200;
            Info.MajorVersion = 4;
            Info.MinorVersion = 3;
            Info.Samples = 0;
            Info.Flags.All = 0;
            Info.Flags.Cursor = 1;
            glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, Info.MajorVersion);
            glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, Info.MinorVersion);

            glfwWindowHint(GLFW_OPENGL_DEBUG_CONTEXT, GL_TRUE);

            if (Info.Flags.Robust)
                glfwWindowHint(GLFW_CONTEXT_ROBUSTNESS, GLFW_LOSE_CONTEXT_ON_RESET);

            glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
            glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GL_TRUE);
            glfwWindowHint(GLFW_SAMPLES, Info.Samples);
            glfwWindowHint(GLFW_STEREO, Info.Flags.Stereo ? GL_TRUE : GL_FALSE);

            ImGuiMenuWindow = glfwCreateWindow(CellEngineConfigDataObject.WidthMenuWindow, CellEngineConfigDataObject.HeightMenuWindow, "Dear ImGui GLFW+OpenGL3 example", NULL, NULL);
            if (ImGuiMenuWindow == nullptr)
            #ifdef WINDOWS_PLATFORM
                ExitProcess(1);
            #endif
            #ifdef UNIX_PLATFORM
                exit(1);
            #endif

            glfwSetWindowPos(ImGuiMenuWindow, CellEngineConfigDataObject.XTopMenuWindow, CellEngineConfigDataObject.YTopMenuWindow);

            if (!Info.Flags.Cursor)
                glfwSetInputMode(ImGuiMenuWindow, GLFW_CURSOR, GLFW_CURSOR_HIDDEN);

            glfwMakeContextCurrent(ImGuiMenuWindow);

            gl3wInit();

            glfwSwapInterval(1);

            IMGUI_CHECKVERSION();
            ImGui::CreateContext();
            ImGuiIO &io = ImGui::GetIO();

            ImGui_ImplGlfw_InitForOpenGL(ImGuiMenuWindow, true);
            constexpr auto glsl_version = "#version 130";
            ImGui_ImplOpenGL3_Init(glsl_version);
        }
        CATCH("preparing imgui menu glfw data");

        return ImGuiMenuWindow;
    };

    static void ImGuiMenuGLFWMainLoop()
    {
        try
        {
            bool Running = true;

            bool ModifiableWindow = false;

            while (!glfwWindowShouldClose(ImGuiMenuWindow) && Running == true)
            {
                if (CellEngineConfigDataObject.ImGuiLightVersion == true)
                    ImGui::StyleColorsLight();
                else
                    ImGui::StyleColorsDark();

                const auto StartTime1 = chrono::high_resolution_clock::now();

                glfwPollEvents();

                const auto StopTime1 = chrono::high_resolution_clock::now();

                const auto StartTime2 = chrono::high_resolution_clock::now();
                glfwMakeContextCurrent(ImGuiMenuWindow);

                glfwSwapInterval(0);
                const auto EndTime1 = chrono::high_resolution_clock::now();

                const auto StartTime3 = chrono::high_resolution_clock::now();

                ImGui_ImplOpenGL3_NewFrame();
                ImGui_ImplGlfw_NewFrame();
                ImGui::NewFrame();

                const auto StopTime3 = chrono::high_resolution_clock::now();

                const auto StartTime4 = chrono::high_resolution_clock::now();

                if (CellEngineConfigDataObject.ImGuiDemoWindowMenu == true)
                    ImGui::ShowDemoWindow();

                ImGuiWindowFlags WindowFlags = 0;
                WindowFlags |= ImGuiWindowFlags_NoMove;
                WindowFlags |= ImGuiWindowFlags_NoResize;

                MenuWindow1(WindowFlags, ModifiableWindow);

                MenuWindow2(WindowFlags, ModifiableWindow);

                const auto StopTime4 = chrono::high_resolution_clock::now();

                const auto StartTime5 = chrono::high_resolution_clock::now();

                ImGui::Render();

                const auto StopTime5 = chrono::high_resolution_clock::now();


                const auto StartTime6 = chrono::high_resolution_clock::now();

                int ImGuiMenuWindowWidth, ImGuiMenuWindowHeight;
                glfwGetFramebufferSize(ImGuiMenuWindow, &ImGuiMenuWindowWidth, &ImGuiMenuWindowHeight);
                glViewport(0, 0, ImGuiMenuWindowWidth, ImGuiMenuWindowHeight);
                constexpr auto BackgroundColor = ImVec4(0.45f, 0.55f, 0.60f, 1.00f);
                glClearColor(BackgroundColor.x * BackgroundColor.w, BackgroundColor.y * BackgroundColor.w, BackgroundColor.z * BackgroundColor.w, BackgroundColor.w);
                glClear(GL_COLOR_BUFFER_BIT);
                ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());

                const auto StopTime6 = chrono::high_resolution_clock::now();

                CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForDrawingImGuiMenu += chrono::duration(StopTime6 - StartTime1);

                DEBUG_LOG_GRAPHICS(LoggersManagerObject.Log(STREAM(GetDurationTimeInOneLineStr(StartTime1, StopTime6, "Time of one frame 1 = ", "Exception in measuring time")));)

                const auto StartTime7 = chrono::high_resolution_clock::now();

                glfwSwapBuffers(ImGuiMenuWindow);

                const auto StopTime7 = chrono::high_resolution_clock::now();

                CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForSwapingGraphicBuffersForDrawingParticles += chrono::duration(StopTime7 - StartTime7);

                DEBUG_LOG_GRAPHICS(LoggersManagerObject.Log(STREAM(GetDurationTimeInOneLineStr(StartTime7, StopTime7, "Time of one frame 2 = ", "Exception in measuring time")));)

                const auto StartTime8 = chrono::high_resolution_clock::now();

                glfwMakeContextCurrent(CellEngineOpenGLVisualiserPointer->Window);

                glfwSwapInterval(1);

                CellEngineOpenGLVisualiserPointer->Render(glfwGetTime());

                glfwSwapBuffers(CellEngineOpenGLVisualiserPointer->Window);

                Running &= (glfwGetKey(CellEngineOpenGLVisualiserPointer->Window, GLFW_KEY_ESCAPE) == GLFW_RELEASE);
                Running &= (glfwWindowShouldClose(CellEngineOpenGLVisualiserPointer->Window) != GL_TRUE);

                const auto StopTime8 = chrono::high_resolution_clock::now();

                CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForDrawingParticlesWithSwapingGraphicBuffers += chrono::duration(StopTime8 - StartTime8);

                DEBUG_LOG_GRAPHICS(LoggersManagerObject.Log(STREAM(GetDurationTimeInOneLineStr(StartTime8, StopTime8, "Time of one frame 3 = ", "Exception in measuring time")));)
            }
        }
        CATCH("executing imgui menu glfw main loop");
    }

    static void ImGuiMenuGLFShutdown()
    {
        try
        {
            ImGui_ImplOpenGL3_Shutdown();
            ImGui_ImplGlfw_Shutdown();
            ImGui::DestroyContext();

            glfwDestroyWindow(ImGuiMenuWindow);
            glfwTerminate();
        }
        CATCH("shutting down imgui menu")
    }

    void StartGraphics()
    {
        try
        {
            LoggersManagerObject.Log(STREAM("START GRAPHICS:"));

            ImGuiMenuWindow = PrepareImGuiMenuGLFWData();

            CellEngineOpenGLVisualiserThreadFunction();

            CellEngineOpenGLVisualiserPointer->PrepareData(CellEngineConfigDataObject.XTopMainWindow, CellEngineConfigDataObject.YTopMainWindow, CellEngineConfigDataObject.WidthMainWindow, CellEngineConfigDataObject.HeightMainWindow);

            ImGuiMenuGLFWMainLoop();

            if (CellEngineConfigDataObject.FullAtomMPIParallelProcessesExecution == true)
            {
                int ValueToSend = 0;
                MPI_Bcast(&ValueToSend, 1, MPI_INT, CellEngineConfigDataObject.MainMPIProcessNumber, MPI_COMM_WORLD);
                MPI_Barrier(MPI_COMM_WORLD);
            }

            ImGuiMenuGLFShutdown();
        }
        CATCH("START GRAPHICS")
    }

public:
    static inline unique_ptr<CellEngineOpenGLVisualiser> CellEngineOpenGLVisualiserPointer;

    #pragma GCC diagnostic push
    #pragma GCC diagnostic ignored "-Wreturn-type"
    static unique_ptr<CellEngineOpenGLVisualiser> CreateCellEngineOpenGLVisualiserObject(const CellEngineConfigData::TypesOfSpace TypeOfSpace)
    {
        switch (TypeOfSpace)
        {
            case CellEngineConfigData::TypesOfSpace::FullAtomSimulationSpace : return make_unique<CellEngineOpenGLVisualiserOfFullAtomSimulationSpace>();
            case CellEngineConfigData::TypesOfSpace::VoxelSimulationSpace : return make_unique<CellEngineOpenGLVisualiserOfVoxelSimulationSpace>();
            default : break;
        }
        return nullptr;
    }
    #pragma GCC diagnostic pop

    static void CellEngineOpenGLVisualiserThreadFunction()
    {
        try
        {
            CellEngineOpenGLVisualiserPointer = CreateCellEngineOpenGLVisualiserObject(CellEngineConfigDataObject.TypeOfSpace);
        }
        CATCH("running cell engine opengl visualiser thread function");
    }
    #endif

public:
    static std::unique_ptr<CellEngineDataFile> CreateCellEngineDataFileObject(const string_view& CellStateFileName)
    {
        if (string_utils::check_end_str(CellStateFileName, ".pdb") == true)
        {
            CellEngineConfigDataObject.TypeOfFileToRead = CellEngineConfigData::TypesOfFileToRead::PDBFile;
            return make_unique<CellEnginePDBDataFileReader>();
        }
        else
        {
            CellEngineConfigDataObject.TypeOfFileToRead = (string_utils::check_end_str(CellStateFileName, ".cif") == false ? CellEngineConfigData::TypesOfFileToRead::BinaryFile : CellEngineConfigData::TypesOfFileToRead::CIFFile);

            switch (CellEngineConfigDataObject.TypeOfSpace)
            {
                case CellEngineConfigData::TypesOfSpace::VoxelSimulationSpace : return make_unique<CellEngineDataBuilderForVoxelSimulationSpace>();
                case CellEngineConfigData::TypesOfSpace::FullAtomSimulationSpace : return make_unique<CellEngineDataBuilderForFullAtomSimulationSpace>();
                default : break;
            }
        }
        return nullptr;
    }

public:
    static void StartMPIAllProcessesForCellEngine()
    {
        if (CellEngineConfigDataObject.FullAtomMPIParallelProcessesExecution == true)
        {
            int LocalCurrentMPIProcessIndex;
            int LocalNumberOfMPIProcesses;

            MPI_Init(0, {});
            MPI_Comm_rank(MPI_COMM_WORLD, &LocalCurrentMPIProcessIndex);
            MPI_Comm_size(MPI_COMM_WORLD, &LocalNumberOfMPIProcesses);

            MPIProcessDataObject.CurrentMPIProcessIndex = LocalCurrentMPIProcessIndex;
            MPIProcessDataObject.NumberOfMPIProcesses = LocalNumberOfMPIProcesses;

            LoggersManagerObject.Log(STREAM("Current MPI Process Index: " << MPIProcessDataObject.CurrentMPIProcessIndex));
            LoggersManagerObject.Log(STREAM("Number of MPI processes: " << MPIProcessDataObject.NumberOfMPIProcesses));
        }
    }

    static void EndMPIAllProcessesForCellEngine()
    {
        if (CellEngineConfigDataObject.FullAtomMPIParallelProcessesExecution == true)
            MPI_Finalize();
    }

    static void SwitchOffLogsWhenMPIOnHelios()
    {
        if (CellEngineConfigDataObject.FullAtomMPIParallelProcessesExecution == true && CellEngineConfigDataObject.OpenGLGraphicsSwitchedOff == true)
            CellEngineUseful::SwitchOffLogs();
    }

public:
    #ifdef USE_OPENGL
    static GLFWwindow* ImGuiMenuWindow;
    #endif

    CellEngineImGuiMenu(const int argc, const char** argv)
    {
        try
        {
            StartLogger();

            ReadInitConfiguration(argc, argv);

            SwitchOffLogsWhenMPIOnHelios();

            StartMPIAllProcessesForCellEngine();

            CellEngineDataFileObjectPointer = CreateCellEngineDataFileObject(CellEngineConfigDataObject.CellStateFileName);

            CellEngineConfigDataObject.UseMainColorForAllBondsBetweenAtoms = true;
            CellEngineConfigDataObject.MainColorForAllBondsBetweenAtoms = CellEngineConfigDataObject.TypeOfFileToRead != CellEngineConfigData::TypesOfFileToRead::PDBFile ? vmath::vec3(0.0, 0.0, 0.0) : vmath::FromVec4ToVec3(sb7::color::Cyan);

            CellEngineDataFileObjectPointer->ReadDataFromFile(true, true, CellEngineConfigDataObject.TypeOfFileToRead);

            #ifdef USE_OPENGL
            if (CellEngineConfigDataObject.OpenGLGraphicsSwitchedOff == false)
                if (CellEngineConfigDataObject.FullAtomMPIParallelProcessesExecution == false || (CellEngineConfigDataObject.FullAtomMPIParallelProcessesExecution == true && MPIProcessDataObject.CurrentMPIProcessIndex == CellEngineConfigDataObject.MainMPIProcessNumber))
                    StartGraphics();
            #endif

            if (CellEngineConfigDataObject.FullAtomMPIParallelProcessesExecution == true && MPIProcessDataObject.CurrentMPIProcessIndex != CellEngineConfigDataObject.MainMPIProcessNumber)
            {
                if (CellEngineConfigDataObject.OpenGLGraphicsSwitchedOff == false)
                    while (true)
                    {
                        int ValueToGet = 0;
                        MPI_Bcast(&ValueToGet, 1, MPI_INT, CellEngineConfigDataObject.MainMPIProcessNumber, MPI_COMM_WORLD);
                        if (ValueToGet == 0)
                        {
                            MPI_Barrier(MPI_COMM_WORLD);
                            break;
                        }
                        else
                        if (ValueToGet == 1)
                            CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateNStepsOfSimulationForWholeCellSpaceInMPIProcess(CellEngineConfigDataObject.NumberOfStepsInSimulationOutside, CellEngineConfigDataObject.NumberOfStepsInSimulationInside);
                        else
                        if (ValueToGet == 2)
                            CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SaveParticlesStatisticsOnce();
                        else
                        if (ValueToGet == 3)
                            CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->JoinReactionsStatisticsFromThreads(CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SavedReactionsMap, CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SimulationStepNumber);
                        else
                        if (ValueToGet == 4)
                            CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SetIncSimulationStepNumber();
                    }
            }

            if (CellEngineConfigDataObject.OpenGLGraphicsSwitchedOff == true)
            {
                if (CellEngineConfigDataObject.FullAtomMPIParallelProcessesExecution == true)
                {
                    MPI_Barrier(MPI_COMM_WORLD);

                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateNStepsOfSimulationForWholeCellSpaceInMPIProcess(CellEngineConfigDataObject.NumberOfStepsInSimulationOutside, CellEngineConfigDataObject.NumberOfStepsInSimulationInside);
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SaveParticlesStatisticsOnce();
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SetIncSimulationStepNumber();
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateNStepsOfSimulationForWholeCellSpaceInMPIProcess(CellEngineConfigDataObject.NumberOfStepsInSimulationOutside, CellEngineConfigDataObject.NumberOfStepsInSimulationInside);
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SaveParticlesStatisticsOnce();
                    if (MPIProcessDataObject.CurrentMPIProcessIndex == CellEngineConfigDataObject.MainMPIProcessNumber)
                        CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SaveHistogramOfParticlesStatisticsToFile();
                    CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->JoinReactionsStatisticsFromThreads(CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SavedReactionsMap, CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SimulationStepNumber);
                    if (MPIProcessDataObject.CurrentMPIProcessIndex == CellEngineConfigDataObject.MainMPIProcessNumber)
                        CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SaveReactionsStatisticsToFile();
                }
                else
                {
                    if (CellEngineConfigDataObject.MultiThreaded == true)
                    {
                        LoggersManagerObject.Log(STREAM("START SIMULATION IN THREADS"));

                        CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateNStepsOfSimulationForWholeCellSpaceInThreads(CellEngineConfigDataObject.NumberOfStepsInSimulationOutside, CellEngineConfigDataObject.NumberOfStepsInSimulationInside);
                        CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SaveParticlesStatisticsOnce();
                        CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SetIncSimulationStepNumber();
                        CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->GenerateNStepsOfSimulationForWholeCellSpaceInThreads(CellEngineConfigDataObject.NumberOfStepsInSimulationOutside, CellEngineConfigDataObject.NumberOfStepsInSimulationInside);
                        CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SaveParticlesStatisticsOnce();
                        CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SaveHistogramOfParticlesStatisticsToFile();
                        CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->JoinReactionsStatisticsFromThreads(CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SavedReactionsMap, CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SimulationStepNumber);
                        CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->SaveReactionsStatisticsToFile();
                    }
                    else
                    {
                        LoggersManagerObject.Log(STREAM("START TEST SIMULATION IN SINGLE THREAD"));

                        CellEngineDataFileObjectPointer->CellEngineFullAtomSimulationSpaceObjectPointer->ReadSavedGeneratedRandomValuesVectorFromFile();

                        RemakeSimulationInSingleThreadWhileGettingSavedRandomValues();
                    }
                }
            }

            EndMPIAllProcessesForCellEngine();
        }
        CATCH("starting imgui menu and whole cell opengl visualization")
    }
};

#ifdef USE_OPENGL
inline GLFWwindow* CellEngineImGuiMenu::ImGuiMenuWindow = nullptr;
#endif

#endif