import vtk
import os

os.chdir('/home/adminc/Documents/admin_cc3d/Output/homo_11x11_240925')

# Create a VTK reader for the file type (e.g., vtkUnstructuredGridReader for .vtu, vtkXMLPolyDataReader for .vtp)
reader = vtk.vtkStructuredPointsReader() 
reader.SetFileName("sim_1_1_1_30500.vtk")
reader.Update()

# Create a mapper to convert the data to graphics primitives
mapper = vtk.vtkDataSetMapper()
mapper.SetInputConnection(reader.GetOutputPort())

# Create an actor to represent the data in the scene
actor = vtk.vtkActor()
actor.SetMapper(mapper)

# Create a renderer and add the actor
renderer = vtk.vtkRenderer()
renderer.AddActor(actor)

# Create a render window and add the renderer
render_window = vtk.vtkRenderWindow()
render_window.AddRenderer(renderer)

# Create an interactor to handle user interaction
render_window_interactor = vtk.vtkRenderWindowInteractor()
render_window_interactor.SetRenderWindow(render_window)

# Initialize and start the interactor
render_window_interactor.Initialize()
render_window.Render()
render_window_interactor.Start()