import os

def genFile(base="log", ext=".txt", folder="logs"):
    # Make sure "logs" folder exists
    if not os.path.exists(folder):
        os.makedirs(folder)
    
    counter = 1
    
    # Loop indefinitely until a unique filename is found
    while True:
        filename = f"{base}{counter}{ext}"
        filepath = os.path.join(folder, filename)
        
        # Check if the file already exists in the current directory
        print(filepath)
        if not os.path.exists(filepath):
            # Create and open the new file safely
            with open(filepath, 'w') as f:
                f.write(f"This is {filename}\n")
            print(f"Successfully created: {filename}")
            return filename  # Can return name of file once created too.
            
        counter += 1
        
genFile()